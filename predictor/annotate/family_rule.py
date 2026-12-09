"""
family_rule.py -- which TF family a protein belongs to, from the domains that define each family.

The earlier calls took the best hit among EVERY Pfam domain the library maps to a family. The map holds
generic domains (HTH_20, HTH_24 and HTH_11 are winged helix-turn-helix motifs shared across many families),
the Lrp family's own ligand domain (AsnC_trans_reg, mapped to ArsR/SmtB) and enzyme or binding-protein folds.
The library also holds no domain for CRP/FNR, Lrp, LexA, sigma factors or H-NS, so for those proteins a weak
generic hit won by default. On the query side this made two Lrp proteins ArsR/SmtB candidates
(M. tuberculosis LrpA NP_217808.1, V. cholerae WP_001918409.1); on the data side it put CRP, Lrp and LexA
sites into the ArsR pool (EXP092).

The rule (`call`), in order:

1. **pfam_ga** -- a *signature* domain of family F (`refs/family_signatures.json`) passes Pfam's gathering
   threshold, sequence and domain. When several families pass, the highest bit score wins. Genome
   discovery names a candidate after the profile that found it only when that family's signature is within
   `DISCOVERY_PRIOR_MARGIN_BITS` of the best (`call(prior_margin=...)`); per-protein callers pass no margin.
2. **homology** -- otherwise, a signature domain of F hits at E <= `weak_evalue` and independent homology
   evidence names F: the nearest curated TF is of family F at >= `homology_min_identity`. This keeps
   near-threshold members such as E. coli ModE (HTH_1 at 26.1 bits against a gathering threshold of 26.6).
3. **none** -- otherwise there is no family call.

**Competitor veto**: the protein is also scanned against `refs/competitor_pfams.hmm`, the domains of regulator
families outside the predictor's set. A competitor domain that passes its gathering threshold with a higher bit
score than F's best signature hit makes the call `competitor` (no family). Without the veto, Lrp-family LrpC and
DeoR-family CsqR pass MarR_2's threshold. `compatible` exempts NarL/FixJ-type response regulators from the
receiver-domain competitor, because the predictor's "LuxR-type / FixJ" family is defined to include them.

The same rule labels the knowledge database's operator sites (site evidence v3, DB stage 6e), so the query
side and the data side now agree on what a family is.
"""
from __future__ import annotations

import functools
import json
import re
from dataclasses import dataclass, field

from predictor import resources

_REFDIR = resources.REFS_DIR
SIGNATURES = _REFDIR / "family_signatures.json"
FAMILY_HMM = _REFDIR / "tf_pfam.hmm"
COMPETITOR_HMM = _REFDIR / "competitor_pfams.hmm"

#: How far (bits) the discovery profile's family may trail the best passing signature domain of another
#: family and still name the candidate (`call(prior_margin=...)`, used by `genome_run.confirm_families`
#: only). A prior used to win whenever its own signature passed, so M. tuberculosis Rv3095 (HxlR 97.8 bits,
#: HTH_5 23.7; identical to MxyR) kept the ArsR name of the profile that found it, and two Vibrio MarR
#: proteins (MarR 46.6 / 46.4 bits vs Fe_dep_repress 36.4 / 40.2) kept DtxR. Bounds: a genuine ArsR member
#: trails MarR_2 by 1.3 bits (unknown-ArsR c1 A0A1E2SIC1, 37.0 vs 35.7), the closest misname trails by 6.2
#: (AOT11_RS10220), and among the 318 curated TFs of the knowledge database (`tf_reference` corrected_v2)
#: the own family never trails another passing family and leads by >= 13.1 bits. 3 bits (an 8-fold
#: likelihood ratio) sits between 1.3 and 6.2. Beyond it the prior can still win through homology
#: (`confirm_families`: the nearest curated TF is of the profile family).
DISCOVERY_PRIOR_MARGIN_BITS = 3.0


@dataclass
class RuleCall:
    """The rule's answer for one protein."""
    family: str | None
    basis: str = "none"                 # 'pfam_ga' | 'homology' | 'competitor' | 'none'
    pfam_acc: str | None = None         # the signature domain the call rests on
    pfam_name: str | None = None
    evalue: float | None = None
    bits: float | None = None
    competitor: str | None = None       # '<family>:<domain>' when a competitor vetoed or outscored
    families_passing: tuple = ()        # every family with a signature passing its threshold
    detail: str = ""
    hits: list = field(default_factory=list, repr=False)

    @property
    def ok(self) -> bool:
        return self.family is not None


@functools.lru_cache(maxsize=1)
def rules() -> dict:
    """The packaged signature/competitor table, with lookup maps added."""
    d = json.loads(SIGNATURES.read_text(encoding="utf-8"))
    d["sig_of"] = {acc: fam for fam, doms in d["signature"].items() for acc in doms}
    d["comp_of"] = {acc: v["family"] for acc, v in d["competitor"].items()}
    return d


def available() -> bool:
    return SIGNATURES.exists() and FAMILY_HMM.exists() and COMPETITOR_HMM.exists()


def families() -> set[str]:
    """Every family the rule can call."""
    return set(rules()["signature"])


@functools.lru_cache(maxsize=1)
def _hmms() -> tuple:
    """(HMMs from both libraries, deduplicated by accession; {acc: (GA seq, GA dom)})."""
    import pyhmmer
    out, seen, ga = [], set(), {}
    for path in (FAMILY_HMM, COMPETITOR_HMM):
        with pyhmmer.plan7.HMMFile(str(path)) as hf:
            for h in hf:
                acc = _s(h.accession).split(".")[0] or _s(h.name)
                if acc in seen:                 # AsnC_trans_reg and PaaX* sit in both files
                    continue
                seen.add(acc)
                out.append(h)
                ga[acc] = h.cutoffs.gathering
    return tuple(out), ga


def _s(x) -> str:
    return x.decode() if isinstance(x, (bytes, bytearray)) else (x or "")


def _clean(seq: str) -> str:
    return re.sub(r"[^A-Z]", "", (seq or "").upper())


def scan(records, *, cpus: int = 0) -> dict[str, list[dict]]:
    """Scan [(id, protein)] against both libraries -> {id: [hit]}. One batched hmmsearch.

    Each hit is {acc, name, evalue, bits, ga}; `ga` is True when the sequence score and the best domain score
    both reach the HMM's gathering thresholds. Hits are reported to E <= 10 so the homology rescue can see a
    near-threshold signature domain.
    """
    import pyhmmer
    hmms, ga = _hmms()
    alpha = pyhmmer.easel.Alphabet.amino()
    digital = [pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=_clean(s)).digitize(alpha)
               for i, s in records if _clean(s)]
    out: dict[str, list[dict]] = {str(i): [] for i, s in records if _clean(s)}
    if not digital:
        return out
    block = pyhmmer.easel.DigitalSequenceBlock(alpha, digital)
    for hits in pyhmmer.hmmer.hmmsearch(list(hmms), block, cpus=cpus):
        acc = _s(hits.query.accession).split(".")[0] or _s(hits.query.name)
        name = _s(hits.query.name)
        g = ga.get(acc)
        for h in hits:
            if not h.reported:
                continue
            dom = max((d.score for d in h.domains), default=float("-inf"))
            out[_s(h.name)].append({"acc": acc, "name": name, "evalue": float(h.evalue), "bits": float(h.score),
                                    "ga": bool(g) and h.score >= g[0] and dom >= g[1]})
    return out


def call(hits: list[dict], *, homolog_family: str | None = None,
         homolog_identity: float | None = None, homolog_evalue: float | None = None,
         homolog_id: str | None = None, prior: str | None = None,
         rescue_over_passing: bool = False, prior_margin: float | None = None) -> RuleCall:
    """Apply the rule to one protein's hits (from `scan`).

    Homology arguments name the family of the protein's nearest characterised relative (a curated TF by
    blastp, or the family's SSN) and the identity to it; they matter when no signature passes its threshold.

    `prior` is a family the caller already has independent evidence for (the discovery profile that found
    the protein). It wins over another family when its own signature passes too (winged-HTH families share
    a fold, so MarR_2 and HTH_5 can both pass on an ArsR protein). With `prior_margin` (bits; discovery
    passes `DISCOVERY_PRIOR_MARGIN_BITS`) it wins only when its best passing signature is within that many
    bits of the best passing signature of any family, so a near-tie goes to the prior and a clear win of
    another family does not; None (the default, every per-protein caller) keeps the unconditional prior.
    A homology rescue of the prior does not
    beat another family whose signature passes: two MarR proteins (MarR at 60 bits, HTH_5 at 16) found by an
    ArsR profile are >= 56 % identical to members of the ArsR SSN, and they are MarR. The rescue applies only
    when no family passes, unless the caller sets `rescue_over_passing` because independent homology picks the
    prior (`genome_run.confirm_families`: the nearest curated TF is of the prior family). The prior never
    overrides the competitor veto, and without its own domain it is not a family call.
    """
    R = rules()
    sig_of, comp_of, compatible = R["sig_of"], R["comp_of"], R.get("compatible", {})
    best_by_fam: dict[str, dict] = {}
    for h in hits:
        f = sig_of.get(h["acc"])
        if f and h["ga"] and (f not in best_by_fam or h["bits"] > best_by_fam[f]["bits"]):
            best_by_fam[f] = h
    passing = tuple(sorted(best_by_fam, key=lambda f: -best_by_fam[f]["bits"]))
    extra = R.get("homology_domains", {}).get(homolog_family or "", {})
    weak = [h for h in hits if (sig_of.get(h["acc"]) == homolog_family or h["acc"] in extra)
            and h["evalue"] <= R["weak_evalue"]] if homolog_family else []
    homologous = bool(homolog_family and homolog_identity is not None
                      and homolog_identity >= R["homology_min_identity"]
                      and (homolog_evalue is None or homolog_evalue <= R["weak_evalue"]))
    rescue = homologous and weak and (prior is None or homolog_family == prior)
    # how far the prior's own passing signature trails the best passing one (0 when it is the best)
    gap = (best_by_fam[passing[0]]["bits"] - best_by_fam[prior]["bits"]) if prior in best_by_fam else None
    prior_wins = gap is not None and (prior_margin is None or gap <= prior_margin)

    if prior and prior_wins:
        fam, best, basis = prior, best_by_fam[prior], "pfam_ga"
        detail = f"{best['name']} passes its gathering threshold ({best['bits']:.1f} bits)"
        if passing[0] != prior:
            top = best_by_fam[passing[0]]
            detail += (f"; {top['name']} ({passing[0]}) also passes, the discovery family is kept"
                       if prior_margin is None else
                       f"; {top['name']} ({passing[0]}) also passes, {gap:.1f} bits higher, within the "
                       f"{prior_margin:g}-bit margin, the discovery family is kept")
    elif passing and not (prior and rescue and rescue_over_passing):
        fam, best, basis = passing[0], best_by_fam[passing[0]], "pfam_ga"
        detail = f"{best['name']} passes its gathering threshold ({best['bits']:.1f} bits)"
        if gap is not None:                 # the prior passes too, but trails by more than the margin
            detail += (f"; the discovery family's {best_by_fam[prior]['name']} ({prior}) also passes, "
                       f"{gap:.1f} bits lower, beyond the {prior_margin:g}-bit margin")
    else:
        if rescue:
            fam, best, basis = homolog_family, min(weak, key=lambda h: h["evalue"]), "homology"
            detail = (f"{best['name']} below its gathering threshold (E={best['evalue']:.1g}) but the nearest "
                      f"relative{' (' + homolog_id + ')' if homolog_id else ''} is {homolog_family} at "
                      f"{homolog_identity:.0%} identity")
        else:
            comp = max((h for h in hits if h["ga"] and h["acc"] in comp_of), key=lambda h: h["bits"], default=None)
            why = "no signature domain of any family passes its gathering threshold"
            if comp:
                why += f"; {comp_of[comp['acc']]} domain {comp['name']} does ({comp['bits']:.1f} bits)"
            return RuleCall(None, "competitor" if comp else "none", competitor=(
                f"{comp_of[comp['acc']]}:{comp['name']}" if comp else None), detail=why, hits=hits)

    comp = max((h for h in hits if h["ga"] and h["acc"] in comp_of
                and fam not in compatible.get(comp_of[h["acc"]], ())), key=lambda h: h["bits"], default=None)
    if comp and comp["bits"] > best["bits"]:
        return RuleCall(None, "competitor", competitor=f"{comp_of[comp['acc']]}:{comp['name']}",
                        families_passing=passing, hits=hits,
                        detail=(f"{comp_of[comp['acc']]} domain {comp['name']} ({comp['bits']:.1f} bits) outscores "
                                f"{fam} signature {best['name']} ({best['bits']:.1f} bits)"))
    return RuleCall(fam, basis, best["acc"], best["name"], best["evalue"], best["bits"],
                    f"{comp_of[comp['acc']]}:{comp['name']}" if comp else None, passing, detail, hits)


def nearest_family_call(seq: str, hits: list[dict], called: str, *, near_family: str | None,
                        near_identity: float | None = None, near_evalue: float | None = None,
                        near_id: str | None = None) -> RuleCall | None:
    """The nearest characterised relative's family, when it differs from the domain call `called` and is
    itself supported; else None.

    Winged-HTH signatures overlap, so on a short ArsR protein MarR_2 can outscore HTH_5 by a bit or two
    (unknown-ArsR c1: A0A1E2SIC1, MarR_2 37.0 vs HTH_5 35.7, nearest curated TF SrnR (ArsR) at 46 %). The
    nearest family wins when its own signature passes, or hits weakly with >= 40 % identity to a curated TF
    or to its SSN, and the protein is no closer to the SSN of the family the domains called. The relative
    must be a real hit (E <= weak_evalue).
    """
    R = rules()
    if not near_family or near_family == called or near_family not in set(R["sig_of"].values()):
        return None
    if near_evalue is not None and near_evalue > R["weak_evalue"]:
        return None
    rc = call(hits, prior=near_family)
    if not (rc.ok and rc.family == near_family):
        ident, src = (near_identity, near_id) if (near_identity or 0) >= R["homology_min_identity"] else (None, None)
        ssn_n = ssn_identity(seq, near_family)
        if ssn_n is not None and (ident is None or ssn_n > ident):
            ident, src = ssn_n, f"{near_family} SSN"
        if ident is None:
            return None
        rc = call(hits, prior=near_family, homolog_family=near_family, homolog_identity=ident,
                  homolog_id=src, rescue_over_passing=True)
        if not (rc.ok and rc.family == near_family):
            return None
    ssn_c, ssn_n = ssn_identity(seq, called), ssn_identity(seq, near_family)
    if ssn_c is not None and (ssn_n is None or ssn_c > ssn_n):
        return None
    rc.detail = (rc.detail.split("; ")[0] + f"; {called} also passes, but the nearest curated TF "
                 f"{near_id or '-'} is {near_family}{f' at {near_identity:.0%}' if near_identity else ''}")
    return rc


def ssn_identity(seq: str, family: str) -> float | None:
    """Best identity of `seq` to any member of `family`'s SSN, by the MMseqs search cluster assignment uses
    (`homolog_selection.build_ssn_db` + `homologs.homolog_sweep`). None when the family has no SSN or the
    search cannot run (MMseqs2 absent)."""
    from predictor.annotate import homolog_selection, homologs
    try:
        db = homolog_selection.build_ssn_db(family)
        sweep = homologs.homolog_sweep(seq, db, sensitivity=7.5, evalue=1e-3, max_seqs=50, cluster=False)
    except Exception:                                   # noqa: BLE001 -- no SSN / no MMseqs: no rescue
        return None
    # MMseqs identity is over the aligned region, which for these families is often the HTH alone (the TetR
    # family is defined by it). A foreign protein can therefore reach 55 % against a member over its HTH
    # (Rv2327, a MarR, against ArsR c7); `call` handles that by letting a passing signature domain of another
    # family win, not by a coverage cut, which dropped genuine divergent TetR and ArsR members (EXP094).
    return max((h.pident for h in sweep.hits), default=None)


def ssn_rescue(seq: str, hits: list[dict], *, families=None) -> RuleCall | None:
    """The homology rescue through the family SSNs: for each SSN family whose signature domain hits the
    protein weakly (E <= weak_evalue), best first, search its SSN; the first family the protein is
    >= homology_min_identity to is called (`basis` 'homology'). None when no family qualifies.

    This keeps divergent SSN members whose signature sits just under its gathering threshold: E. coli ModE
    (HTH_1 26.1 vs 26.6 bits; 100 % identical to its LysR_ModE clade) and most of the unknown-ArsR c9
    panel (HTH_5 at 15-32 bits). `families` restricts the search (default: the twelve SSN families)."""
    from predictor.annotate import ssn_clusters
    R = rules()
    allowed = set(families) if families is not None else set(ssn_clusters.FAMILIES)
    best = {}
    extra = {acc: f for f, doms in R.get("homology_domains", {}).items() if not f.startswith("_") for acc in doms}
    for h in hits:
        f = R["sig_of"].get(h["acc"]) or extra.get(h["acc"])
        if f in allowed and h["evalue"] <= R["weak_evalue"] and (f not in best or h["evalue"] < best[f]):
            best[f] = h["evalue"]
    for fam in sorted(best, key=best.get):
        ident = ssn_identity(seq, fam)
        if ident is None or ident < R["homology_min_identity"]:
            continue
        rc = call(hits, homolog_family=fam, homolog_identity=ident,
                  homolog_id=f"{ssn_clusters.family_tag(fam)} SSN", prior=fam)
        if rc.ok:
            return rc
    return None


def classify(seq: str, **homology) -> RuleCall:
    """Rule call for one protein sequence."""
    return call(scan([("q", seq)]).get("q", []), **homology)
