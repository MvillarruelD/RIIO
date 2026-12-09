"""
family_db.py -- holistic TF-family classification (Phase 0.2).

Classifies a TF into ANY family, not just the two archetypes. Two complementary, cross-platform paths:

  HMM (primary)  -- pyhmmer hmmscan against a Pfam HMM library built from the 89 Pfam domains that
                    appear across the 531-TF operators_db. Domain-based, family-level, principled.
  blastp (fallback / corroboration) -- nearest neighbour against a broad reference of 318 TFs
                    (operators_db with sequences + the curated ArsR/SmtB & MerR set), spanning 22
                    families. Always available; links divergent families the MMseqs prefilter misses.

Both references/libraries are built once from the existing curated data (no manual curation). The Pfam
HMMs are fetched from the InterPro API. Family labels come from operators_db's own `protein_family`.

  build       python family_db.py build      # broad blastp reference + Pfam HMM library
  classify    python family_db.py classify <fasta|seq>
"""
from __future__ import annotations

import collections
import glob
import gzip
import json
import shutil
import sys
import tempfile
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

from predictor import resources

from predictor.annotate.genome_resolver import is_dna, _blast, _run, _write_fasta
from predictor.input_validation import path_exists

_REPO = Path(__file__).resolve().parents[2]

#: E-value at or below which a Pfam HMM hit, or the nearest reference by blastp, supports a family
#: call without a low-confidence flag.
FAMILY_EVALUE = 1e-3
_OPDB_TFS = _REPO.parent / "5.8 Promoters" / "operators_db" / "transcription_factors"
_CURATED_TFS = _REPO.parent / "5.8 Promoters" / "arsr_merr_families" / "transcription_factors"
_REFDIR = resources.REFS_DIR
_ALL_FAA = _REFDIR / "all_tfs.faa"
_ALL_JSON = _REFDIR / "all_tfs.json"

#: Shortest sequence allowed into the blastp nearest-neighbour reference. The smallest genuine
#: one-component regulators (ArsR/SmtB, CsoR) run ~90-110 aa, so anything below this is a fragment.
MIN_REFERENCE_LEN = 90
_PFAM_HMM = _REFDIR / "tf_pfam.hmm"
_PFAM_MAP = _REFDIR / "pfam_to_family.json"


def _pfam_map() -> dict:
    """Pfam accession/name -> family (former refs/pfam_to_family.json), from the knowledge database."""
    from predictor import kb_db
    if kb_db.available():
        return kb_db.pfam_to_family()
    return json.loads(_PFAM_MAP.read_text(encoding="utf-8")) if _PFAM_MAP.exists() else {}


def _tf_meta() -> dict:
    """TF id -> metadata (former refs/all_tfs.json), from the knowledge database."""
    from predictor import kb_db
    if kb_db.available():
        return kb_db.all_tfs()
    return json.loads(_ALL_JSON.read_text(encoding="utf-8")) if _ALL_JSON.exists() else {}


def _tf_reference_fasta() -> list[tuple[str, str]]:
    """The blastp family reference records (former refs/all_tfs.faa), from the knowledge database."""
    from predictor import kb_db
    if kb_db.available():
        return kb_db.all_tfs_fasta()
    if not _ALL_FAA.exists():
        build_reference()
    out, name, buf = [], None, []
    for line in _ALL_FAA.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        out.append((name, "".join(buf)))
    return out

_INTERPRO_HMM = "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/{acc}?annotation=hmm"


@dataclass
class FamilyCall:
    family: str | None
    pfam_id: str | None = None
    pfam_name: str | None = None
    method: str = "none"            # 'hmm' | 'blastp' | 'ssn' | 'structure' | 'none'
    confidence: float = 0.0         # [0,1]
    nearest_tf: str | None = None
    evidence: str = ""
    flags: list = field(default_factory=list)
    struct_family: str | None = None   # third axis (annotate.family_struct); None if no structure/foldseek
    struct_tm: float = 0.0             # query-normalised TM of the winning reference fold
    nearest_identity: float | None = None  # actual blastp identity; never a family-confidence surrogate
    nearest_evalue: float | None = None


# --------------------------------------------------------------------------- reference build
def _iter_tf_yamls():
    import yaml
    if not resources.legacy_workspace_enabled():
        return
    for src, root in (("operators_db", _OPDB_TFS), ("curated", _CURATED_TFS)):
        for f in sorted(glob.glob(str(root / "**" / "*.yaml"), recursive=True)):
            try:
                d = yaml.safe_load(open(f, encoding="utf-8"))
            except Exception:
                continue
            if isinstance(d, dict) and d.get("id"):
                yield src, d


def build_reference(out_faa: Path = _ALL_FAA, out_json: Path = _ALL_JSON) -> int:
    """Broad blastp reference (FASTA + metadata) from operators_db + curated TFs, spanning families."""
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    meta, records, seen = {}, [], set()
    skipped = []
    for src, d in _iter_tf_yamls():
        seq = ((d.get("sequence") or {}).get("protein") or "").replace("\n", "").strip()
        if not seq:
            continue
        tid = d["id"]
        if tid in seen:
            continue
        # Fragments cannot serve as a nearest-neighbour reference: they are too short to produce a
        # meaningful blastp alignment, and any hit they do win is spurious -- which then becomes a
        # confident-looking family call. Five curated records shared one 24-aa fragment; excluding them
        # here keeps the shipped reference honest even while the upstream yamls are incomplete.
        # `env/verify_tf_reference.py` reports every record filtered out this way.
        if len(seq) < MIN_REFERENCE_LEN:
            skipped.append((tid, len(seq)))
            continue
        seen.add(tid)
        cls = d.get("classification") or {}
        meta[tid] = {
            "family": cls.get("protein_family"),
            "family_group": cls.get("family_group"),
            "pfam": [(p.get("id") if isinstance(p, dict) else p)
                     for p in (cls.get("pfam") or []) if p],
            "uniprot": (d.get("identifiers") or {}).get("uniprot"),
            "organism": (d.get("organism") or {}).get("species"),
            "source": src,
        }
        records.append((tid, seq))
    # newline="\n" everywhere a vendored reference is written -- see tf_record.build_reference for why
    with out_faa.open("w", encoding="ascii", newline="\n") as fh:
        for rid, seq in records:
            fh.write(f">{rid}\n{seq}\n")
    out_json.write_text(json.dumps(meta), encoding="utf-8", newline="\n")
    if skipped:
        print(f"  build_reference: skipped {len(skipped)} fragment record(s) "
              f"(<{MIN_REFERENCE_LEN} aa): {', '.join(f'{t}({n}aa)' for t, n in skipped)}")
    return len(records)


# --------------------------------------------------------------------------- Pfam HMM library
def _pfam_family_votes():
    """Collect {pfam_acc -> Counter(family)} and {pfam_acc -> name} from operators_db."""
    votes = collections.defaultdict(collections.Counter)
    names = {}
    for _src, d in _iter_tf_yamls():
        cls = d.get("classification") or {}
        fam = cls.get("protein_family")
        for p in (cls.get("pfam") or []):
            acc = p.get("id") if isinstance(p, dict) else p
            nm = p.get("name") if isinstance(p, dict) else None
            if acc and fam:
                votes[acc][fam] += 1
                if nm:
                    names[acc] = nm
    return votes, names


def build_pfam_hmm_library(out_hmm: Path = _PFAM_HMM, out_map: Path = _PFAM_MAP,
                           rebuild: bool = False) -> int:
    """Fetch the operators_db Pfam HMMs from InterPro into one HMM file; write pfam->family map."""
    out_hmm.parent.mkdir(parents=True, exist_ok=True)
    votes, names = _pfam_family_votes()
    fam_of = {acc: c.most_common(1)[0][0] for acc, c in votes.items()}
    if out_hmm.exists() and out_map.exists() and not rebuild:
        return sum(1 for _ in out_hmm.read_text(encoding="ascii", errors="replace").splitlines()
                   if _.startswith("NAME"))
    pmap, n_ok = {}, 0
    with out_hmm.open("w", encoding="ascii", errors="replace", newline="\n") as out:
        for acc in sorted(fam_of):
            try:
                raw = urllib.request.urlopen(_INTERPRO_HMM.format(acc=acc), timeout=30).read()
                txt = gzip.decompress(raw).decode("ascii", "replace")
            except Exception:
                continue
            out.write(txt if txt.endswith("\n") else txt + "\n")
            fam = fam_of[acc]
            pmap[acc] = fam
            if acc in names:
                pmap[names[acc]] = fam            # hmmscan reports the HMM NAME, not the accession
            n_ok += 1
    out_map.write_text(json.dumps(pmap), encoding="utf-8", newline="\n")
    return n_ok


# --------------------------------------------------------------------------- classifiers
def _to_protein(seq: str) -> str:
    if not is_dna(seq):
        return seq.replace("\n", "").strip()
    from predictor.annotate.genome_scan import translate_cds
    return translate_cds(seq.replace("\n", "").strip().upper())


def hmm_classify(prot: str):
    """The family rule's domain call -> (acc, name, family, e, bits), or None.

    A family is called only from one of its SIGNATURE domains passing Pfam's gathering threshold, with no
    competitor domain (CRP/FNR, Lrp/AsnC, LexA, ...) outscoring it (`annotate.family_rule`, EXP093). The best
    hit among every mapped domain, which this used to return, let generic winged-HTH domains and Lrp's own
    AsnC domain call two Lrp proteins ArsR/SmtB. `_legacy_hmm_classify` keeps that behaviour for comparison.
    """
    from predictor.annotate import family_rule
    if not family_rule.available():
        return None
    try:
        import pyhmmer  # noqa: F401
    except ImportError:
        return None
    rc = family_rule.classify(prot)
    return (rc.pfam_acc, rc.pfam_name, rc.family, rc.evalue, rc.bits) if rc.ok else None


def _legacy_hmm_classify(prot: str):
    """Before EXP093: best hit among every mapped Pfam at any E -> (acc, name, family, e, bits). Not used by
    the pipeline; kept so the old call can be reproduced."""
    pmap = _pfam_map()
    if not _PFAM_HMM.exists() or not pmap:
        return None
    try:
        import pyhmmer
    except ImportError:
        return None
    alpha = pyhmmer.easel.Alphabet.amino()
    q = pyhmmer.easel.TextSequence(name=b"query", sequence=prot).digitize(alpha)
    with pyhmmer.plan7.HMMFile(str(_PFAM_HMM)) as hf:
        hmms = list(hf)
    def _s(x):
        return x.decode() if isinstance(x, (bytes, bytearray)) else (x or "")

    best = None
    for top in pyhmmer.hmmer.hmmscan([q], hmms):
        for hit in top:
            name = _s(hit.name)
            acc = _s(hit.accession).split(".")[0] or name
            fam = pmap.get(acc) or pmap.get(name)
            if fam and (best is None or hit.evalue < best[3]):
                best = (acc, name, fam, hit.evalue, hit.score)
    return best


def blastp_classify(prot: str, *, exclude_id=None, reference=None, evalue: float = 100.0):
    """Nearest curated/operators_db TF by blastp -> (nearest_id, family, pident, evalue)."""
    tmp = Path(tempfile.mkdtemp(prefix="famclass_"))
    meta = _tf_meta()
    try:
        if reference:
            shutil.copy(reference, tmp / "db.faa")
        else:
            # The TF reference (sequences + metadata) lives in the knowledge database, in the version its
            # `tf_reference` policy names; the blastp database is built from it here, as it was from the
            # former refs/all_tfs.faa.
            _write_fasta(tmp / "db.faa", _tf_reference_fasta())
        _run([_blast("makeblastdb"), "-in", "db.faa", "-dbtype", "prot", "-out", "db"], cwd=tmp)
        _write_fasta(tmp / "q.faa", [("query", prot)])
        _run([_blast("blastp"), "-query", "q.faa", "-db", "db", "-evalue", evalue,
              "-outfmt", "6 sseqid pident evalue bitscore", "-max_target_seqs", 50,
              "-out", "h.tsv"], cwd=tmp)
        best = {}
        for line in (tmp / "h.tsv").read_text().splitlines():
            if not line.strip():
                continue
            sid, pid, ev, bits = line.split("\t")
            if sid == exclude_id:
                continue
            bits = float(bits)
            if sid not in best or bits > best[sid][2]:
                best[sid] = (float(pid) / 100.0, float(ev), bits)
        if not best:
            return None
        top = sorted(best.items(), key=lambda kv: -kv[1][2])[0]
        sid, (pid, ev, _b) = top
        return sid, meta.get(sid, {}).get("family"), pid, ev
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _structure_axis(cif, uniprot_acc):
    """Third evidence axis: fold similarity to the family-representative structures.

    `annotate.family_struct` is NOT part of this release -- it needs Foldseek and a curated
    reference-fold set, neither of which ships here -- so this axis is inert by design and returns
    None. The hook is kept because `FamilyCall` carries the struct fields and the two sequence axes
    are written to combine with it; installing the module enables the axis with no other change.

    Never raises: an absent module, an absent structure and an absent Foldseek are all normal.
    """
    if not (cif or uniprot_acc):
        return None
    try:
        from predictor.annotate import family_struct           # type: ignore[attr-defined]
    except Exception:
        return None
    try:
        sc = family_struct.structure_classify(cif, uniprot_acc=uniprot_acc)
        return sc if sc.available else None
    except Exception:
        return None


def classify_family(seq: str, *, exclude_id=None, prefer: str = "hmm",
                    cif: str | None = None, uniprot_acc: str | None = None) -> FamilyCall:
    """Holistic family call from three independent axes, in decreasing order of reliability:

      1. **Pfam HMM**   -- domain-level, principled, spans every family in `pfam_to_family.json`.
      2. **blastp**     -- nearest curated TF; catches families the HMM library misses.
      3. **structure**  -- fold similarity to a family-representative set (Foldseek). Requires both a
         structure (`cif`, or a `uniprot_acc` to pull from AFDB) and the optional
         `annotate.family_struct` module, which is NOT shipped in this release. Absent it, the call
         rests on axes 1 and 2 and every `struct_*` field is None.

    The call is **agnostic of the SSN cluster DB** -- none of the three axes is limited to the families
    that happen to have clusters (that is `ssn_clusters.FAMILIES`, a different, smaller set).

    Structure **corroborates but never overrides** a confident HMM call, for one measured reason: its
    reference set is CLOSED (12 folds), so a family outside it is silently forced onto the nearest fold
    (e.g. SoxS/AraC-XylS -> TetR/AcrR at qTM 0.35), whereas the HMM library knows AraC/XylS and calls it
    correctly. Structure's real job is the twilight zone -- when HMM and blastp both come up empty, a
    confident fold match (qTM >= 0.5) is the only remaining evidence, which is exactly the case Rondon
    et al. argue for.
    """
    prot = _to_protein(seq)
    hmm = hmm_classify(prot) if prefer == "hmm" else None
    # BLAST is corroborating/fallback evidence. A confident HMM call must remain usable when BLAST+
    # is not installed (or its subprocess fails); previously the unconditional call made the primary,
    # self-contained pyhmmer route fail before its result could be returned.
    bp = None
    bp_error = None
    try:
        bp = blastp_classify(prot, exclude_id=exclude_id)
    except Exception as exc:
        bp_error = f"{type(exc).__name__}: {exc}"
    sc = _structure_axis(cif, uniprot_acc)
    s_fam = sc.family if sc else None
    s_tm = sc.tm if sc else 0.0

    tie = None
    if hmm and bp and bp[1] != hmm[2]:
        # the domains called one family, the nearest curated TF names another: overlapping winged-HTH
        # signatures, decided by homology (family_rule.nearest_family_call, EXP093)
        from predictor.annotate import family_rule
        if family_rule.available():
            rch = family_rule.scan([("q", prot)])["q"]
            nr = family_rule.nearest_family_call(prot, rch, hmm[2], near_family=bp[1], near_identity=bp[2],
                                                 near_evalue=bp[3], near_id=bp[0])
            if nr is not None:
                hmm = (nr.pfam_acc, nr.pfam_name, nr.family, nr.evalue, nr.bits)
                tie = nr.detail
    if hmm:
        acc, name, fam, ev, bits = hmm
        conf = max(0.0, min(1.0, -__import__("math").log10(max(ev, 1e-300)) / 50.0))
        flags = [] if conf > 0.2 else ["weak HMM match"]
        if tie:
            flags.append(f"family by nearest relative: {tie}")
        ev_txt = f"Pfam {acc}/{name} e={ev:.1g}"
        if s_fam:
            if s_fam == fam:
                conf = min(1.0, conf + 0.1)                    # independent axes agree
                ev_txt += f"; structure agrees ({sc.target} qTM={s_tm:.2f})"
            else:
                flags.append(f"structure disagrees: fold nearest {s_fam} ({sc.target} qTM={s_tm:.2f}) "
                             f"-- HMM kept (structural reference set is closed)")
        if bp_error:
            flags.append("blastp corroboration unavailable; family call rests on Pfam HMM")
        return FamilyCall(fam, acc, name, "hmm", round(conf, 3),
                          bp[0] if bp else None, ev_txt, flags, s_fam, s_tm,
                          bp[2] if bp else None, bp[3] if bp else None)
    # No signature domain passes its threshold. The nearest curated TF can still name the family, but only
    # with the family's own domain behind it (EXP093): a nearest neighbour alone made a 70-aa fragment TetR.
    from predictor.annotate import family_rule
    rule_on = family_rule.available()
    if rule_on:
        try:
            rc = family_rule.classify(prot, **({"homolog_family": bp[1], "homolog_identity": bp[2],
                                                 "homolog_evalue": bp[3], "homolog_id": bp[0]} if bp else {}))
        except ImportError:
            rule_on = False
    if rule_on and not rc.ok and rc.basis == "none":
        # the nearest curated TF does not carry the family, but the family's SSN may: E. coli ModE has no
        # curated LysR neighbour above 32 % and is 100 % identical to its LysR_ModE clade
        rs = family_rule.ssn_rescue(prot, rc.hits)
        if rs is not None:
            return FamilyCall(rs.family, rs.pfam_acc, rs.pfam_name, "ssn", 0.5, bp[0] if bp else None,
                              rs.detail, [f"family kept by homology: {rs.detail}"], s_fam, s_tm,
                              bp[2] if bp else None, bp[3] if bp else None)
    if rule_on and not rc.ok:
        flags = [f"no family: {rc.detail}"]
        if bp:
            flags.append(f"nearest curated TF {bp[0]} ({bp[1]}) at {bp[2]:.0%} identity, e={bp[3]:.1g}: not a "
                         f"family call without the family's own domain")
        if bp_error:
            flags.append("blastp unavailable; install BLAST+ to enable the homology rescue")
        return FamilyCall(None, method="none", nearest_tf=bp[0] if bp else None, flags=flags,
                          struct_family=s_fam, struct_tm=s_tm,
                          nearest_identity=bp[2] if bp else None, nearest_evalue=bp[3] if bp else None)
    if bp:
        sid, fam, pid, ev = bp
        flags = [] if ev <= FAMILY_EVALUE else [f"low-confidence family (nearest {sid} at e={ev:.1g})"]
        if rule_on and rc.basis == "pfam_ga":          # only reachable with prefer != "hmm"
            conf = max(0.0, min(1.0, -__import__("math").log10(max(rc.evalue, 1e-300)) / 50.0))
            return FamilyCall(rc.family, rc.pfam_acc, rc.pfam_name, "hmm", round(conf, 3), sid, rc.detail, [],
                              s_fam, s_tm, pid, ev)
        if rule_on:
            # the homology rescue: signature domain below threshold, nearest TF of that family >= 40 %
            flags.append(f"family kept by homology: {rc.detail}")
            return FamilyCall(rc.family, rc.pfam_acc, rc.pfam_name, "blastp", round(pid, 3), sid,
                              f"nearest {sid} id={pid:.0%} e={ev:.1g}; {rc.pfam_name} e={rc.evalue:.1g}",
                              flags, s_fam, s_tm, pid, ev)
        ev_txt = f"nearest {sid} id={pid:.0%} e={ev:.1g}"
        conf = pid
        # a weak blastp call that the fold corroborates is worth more than either alone
        if s_fam and s_fam == fam:
            conf = min(1.0, conf + 0.15)
            ev_txt += f"; structure agrees ({sc.target} qTM={s_tm:.2f})"
        elif s_fam and sc.confident and ev > 1e-3:
            # blastp is weak AND structure is confident and says otherwise -> prefer the fold
            return FamilyCall(s_fam, None, None, "structure", round(s_tm, 3), sid,
                              f"fold {sc.target} qTM={s_tm:.2f} (blastp weak: {sid} e={ev:.1g})",
                              ["structure-led call: sequence evidence weak; reference set is closed",
                               f"blastp suggested {fam}"], s_fam, s_tm, pid, ev)
        return FamilyCall(fam, None, None, "blastp", round(conf, 3), sid, ev_txt, flags, s_fam, s_tm,
                          pid, ev)
    if s_fam and sc.confident:
        # the twilight-zone case: no HMM, no blastp -- the fold is the only evidence left
        return FamilyCall(s_fam, None, None, "structure", round(s_tm, 3), None,
                          f"fold {sc.target} qTM={s_tm:.2f} (no HMM/blastp evidence)",
                          ["structure-only call; the reference fold set is closed, so a family "
                           "outside it cannot be named"], s_fam, s_tm)
    flags = ["no family evidence (HMM + blastp both empty)"]
    if bp_error:
        flags.append("blastp unavailable; install BLAST+ to enable nearest-neighbour fallback")
    if sc and s_fam:
        flags.append(f"structure inconclusive: nearest {s_fam} qTM={s_tm:.2f} < {family_struct_tm_floor()}")
    return FamilyCall(None, flags=flags, struct_family=s_fam, struct_tm=s_tm)


def family_struct_tm_floor() -> float:
    """The qTM below which a fold match is inconclusive.

    0.5 is the fallback used whenever the optional `family_struct` module is absent, which is the
    normal case in this release. It only ever reaches a message string, never a decision.
    """
    try:
        from predictor.annotate import family_struct           # type: ignore[attr-defined]
        return family_struct.TM_CONFIDENT
    except Exception:
        return 0.5


# --------------------------------------------------------------------------- CLI / self-test
def _main(argv):
    if argv and argv[0] == "build":
        n = build_reference()
        print(f"broad reference: {n} TFs -> {_ALL_FAA.name}")
        m = build_pfam_hmm_library()
        print(f"Pfam HMM library: {m} HMMs -> {_PFAM_HMM.name}")
    elif argv and argv[0] == "classify":
        seq = argv[1]
        if path_exists(seq):
            seq = "".join(l.strip() for l in Path(seq).read_text(encoding="utf-8").splitlines()
                          if not l.startswith(">"))
        print(classify_family(seq))
    else:
        _demo()


def _demo() -> None:
    """Classify packaged exemplars; no unpublished source files or reference writes."""
    if not _PFAM_HMM.is_file():
        raise RuntimeError("packaged family reference is incomplete; reinstall RIIO")
    metadata = _tf_meta()
    records = dict(_tf_reference_fasta())
    for family in ("MerR", "TetR/AcrR", "LysR-type (LTTR)"):
        ident = next((ident for ident in records if metadata.get(ident, {}).get("family") == family), None)
        if ident is None:
            raise AssertionError(f"packaged reference has no {family} exemplar")
        call = classify_family(records[ident], exclude_id=ident)
        print(f"{ident}: family={call.family} via {call.method}")
        assert call.family == family, f"expected {family}, got {call.family}"
    print("OK: packaged family classification across MerR, TetR and LysR.")


if __name__ == "__main__":
    _main(sys.argv[1:])
