"""The family rule (EXP093): a family is called from its own signature domain, not from any mapped domain.

The cases are the ones that broke the previous call: M. tuberculosis LrpA (Rv3291c, an Lrp/AsnC regulator)
was discovered by the ArsR profiles and classified ArsR/SmtB through AsnC_trans_reg, a domain the library
mapped to ArsR; E. coli ModE sits just under HTH_1's gathering threshold and must survive through homology.
"""
from __future__ import annotations

from types import SimpleNamespace as NS

import pytest

pytest.importorskip("pyhmmer")

from predictor.annotate import family_db, family_rule, genome_scan  # noqa: E402
from predictor import genome_run  # noqa: E402

LRPA = ("MNEALDDIDRILVRELAADGRATLSELATRAGLSVSAVQSRVRRLESRGVVQGYSARINPEAVGHLLSAFVAITPLDPSQPDDAPARLEHIEEVESCY"
        "SVAGEESYVLLVRVASARALEDLLQRIRTTANVRTRSTIILNTFYSDRQHIP")
ARSR = ("MSFLLPIQLFKILADETRLGIVLLLSELGELCVCDLCTALDQSQPKISRHLALLRESGLLLDRKQGKWVHYRLSPHIPAWAAKIIDEAWRCEQEKVQAIV"
        "RNLARQNCSGDSKNICS")
MODE = ("MQAEILLTLKLQQKLFADPRRISLLKHIALSGSISQGAKDAGISYKSAWDAINEMNQLSEHILVERATGGKGGGGAVLTRYGQRLIQLYDLLAQIQQKA"
        "FDVLSDDDALPLNSLLAAISRFSLQTSARNQWFGTITARDHDDVQQHVDVLLADGKTRLKVAITAQSGARLGLDEGKEVLILLKAPWVGITQDEAVAQNA"
        "DNQLPGIISHIERGAEQCEVLMALPDGQTLCATVPVNEATSLQQGQNVTAYFNADSVIIATLC")

pytestmark = pytest.mark.skipif(not family_rule.available(), reason="family rule data not packaged")


def test_signature_and_competitor_domains_do_not_overlap():
    r = family_rule.rules()
    assert not set(r["sig_of"]) & set(r["comp_of"])
    # the generic and foreign domains that caused EXP092 must never call a family
    for acc in ("PF12840", "PF13412", "PF01037", "PF08279"):     # HTH_20, HTH_24, AsnC_trans_reg, HTH_11
        assert acc not in r["sig_of"]


def test_lrp_protein_is_not_arsr():
    rc = family_rule.classify(LRPA)
    assert rc.family is None and rc.basis == "competitor" and rc.competitor.startswith("Lrp/AsnC")
    # an ArsR-labelled nearest neighbour does not rescue it: the competitor still outscores
    rc = family_rule.classify(LRPA, homolog_family="ArsR/SmtB", homolog_identity=0.6, homolog_evalue=1e-30)
    assert rc.family is None


def test_genuine_arsr_passes_on_its_signature():
    rc = family_rule.classify(ARSR)
    assert rc.family == "ArsR/SmtB" and rc.basis == "pfam_ga" and rc.pfam_name == "HTH_5"


def test_mode_is_kept_only_through_homology():
    assert family_rule.classify(MODE).family is None
    rc = family_rule.classify(MODE, homolog_family="LysR-type (LTTR)", homolog_identity=0.95, homolog_evalue=1e-90)
    assert rc.family == "LysR-type (LTTR)" and rc.basis == "homology"
    # homology to a family whose domain is absent is not enough
    assert family_rule.classify(MODE, homolog_family="TetR/AcrR", homolog_identity=0.95).family is None


def test_classifier_does_not_fall_back_to_a_nearest_neighbour_for_a_foreign_protein(monkeypatch):
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: ("BarR_Q4J717", "ArsR/SmtB", 0.45, 1e-20))
    monkeypatch.setattr(family_db, "_structure_axis", lambda *_a, **_k: None)
    call = family_db.classify_family(LRPA)
    assert call.family is None and call.method == "none"
    assert any("Lrp/AsnC" in f for f in call.flags)


def test_classifier_keeps_mode_by_homology(monkeypatch):
    monkeypatch.setattr(family_db, "blastp_classify",
                        lambda *_a, **_k: ("ModE_P0A9G8", "LysR-type (LTTR)", 0.99, 1e-150))
    monkeypatch.setattr(family_db, "_structure_axis", lambda *_a, **_k: None)
    call = family_db.classify_family(MODE)
    assert call.family == "LysR-type (LTTR)" and call.method == "blastp"
    assert any("homology" in f for f in call.flags)


def test_census_drops_the_lrp_protein():
    got = {c.protein_id: c.family for c in genome_scan.scan_proteins([("lrpA", LRPA), ("arsR", ARSR)])}
    assert got == {"arsR": "ArsR/SmtB"}


def test_discovery_drops_foreign_and_relabels_other_family(monkeypatch):
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: None)
    monkeypatch.setattr(family_rule, "ssn_identity", lambda *_a, **_k: None)
    cands = [NS(protein_id="lrpA", sequence=LRPA, family="ArsR", profile="mtNmtR"),
             NS(protein_id="arsR", sequence=ARSR, family="ArsR", profile="BsCzrA"),
             NS(protein_id="arsR_as_merr", sequence=ARSR, family="MerR", profile="PbrR")]
    kept, changes = genome_run.confirm_families(cands)
    assert [c.protein_id for c in kept] == ["arsR", "arsR_as_merr"]
    assert kept[1].family == "ArsR"                     # relabelled to the rule's family tag
    why = {r["protein_id"]: r for r in changes}
    assert why["lrpA"]["action"] == "dropped" and why["lrpA"]["basis"] == "competitor"
    assert why["arsR_as_merr"]["action"] == "relabelled" and why["arsR_as_merr"]["rule_family"] == "ArsR/SmtB"


def test_discovery_keeps_a_divergent_ssn_member(monkeypatch):
    """ModE as a LysR-profile candidate: HTH_1 is under its threshold, the SSN rescue keeps it."""
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: None)
    monkeypatch.setattr(family_rule, "ssn_identity", lambda _s, fam: 0.97 if fam == "LysR-type (LTTR)" else None)
    kept, changes = genome_run.confirm_families([NS(protein_id="modE", sequence=MODE, family="LysR",
                                                    profile="LysR_ModE")])
    assert [c.protein_id for c in kept] == ["modE"] and changes == []
    monkeypatch.setattr(family_rule, "ssn_identity", lambda *_a, **_k: None)
    kept, changes = genome_run.confirm_families([NS(protein_id="modE", sequence=MODE, family="LysR",
                                                    profile="LysR_ModE")])
    assert kept == [] and changes[0]["action"] == "dropped"


def test_prior_family_wins_when_its_own_signature_also_passes():
    hits = [{"acc": "PF12802", "name": "MarR_2", "evalue": 1e-12, "bits": 37.0, "ga": True},
            {"acc": "PF01022", "name": "HTH_5", "evalue": 2e-12, "bits": 36.0, "ga": True}]
    assert family_rule.call(hits).family == "MarR/SlyA"
    assert family_rule.call(hits, prior="ArsR/SmtB").family == "ArsR/SmtB"


def test_classifier_keeps_mode_through_its_ssn_when_no_curated_neighbour_carries_it(monkeypatch):
    """The curated reference holds no ModE: its nearest TF is MarR-family MhqR at 32 %. The SSN rescues it."""
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: ("MhqR_Q2FVA7", "MarR/SlyA", 0.318, 0.42))
    monkeypatch.setattr(family_db, "_structure_axis", lambda *_a, **_k: None)
    monkeypatch.setattr(family_rule, "ssn_identity", lambda _s, fam: 1.0 if fam == "LysR-type (LTTR)" else None)
    call = family_db.classify_family(MODE)
    assert call.family == "LysR-type (LTTR)" and call.method == "ssn"
    monkeypatch.setattr(family_rule, "ssn_identity", lambda *_a, **_k: None)
    assert family_db.classify_family(MODE).family is None


def test_another_family_passing_beats_a_homology_rescue_of_the_prior():
    """M. tuberculosis Rv2327 (NP_216843.1): MarR at 62 bits passes, HTH_5 at 16.5 does not, and it is 56 %
    identical to a member of the ArsR SSN. Found by an ArsR profile, it is relabelled MarR, not kept ArsR."""
    hits = [{"acc": "PF01047", "name": "MarR", "evalue": 2.3e-21, "bits": 61.8, "ga": True},
            {"acc": "PF01022", "name": "HTH_5", "evalue": 3.3e-07, "bits": 16.5, "ga": False}]
    rc = family_rule.call(hits, prior="ArsR/SmtB", homolog_family="ArsR/SmtB", homolog_identity=0.56)
    assert rc.family == "MarR/SlyA" and rc.basis == "pfam_ga"
    # with no other family passing, the same rescue keeps the prior
    rc = family_rule.call(hits[1:], prior="ArsR/SmtB", homolog_family="ArsR/SmtB", homolog_identity=0.56)
    assert rc.family == "ArsR/SmtB" and rc.basis == "homology"


def test_discovery_keeps_the_profile_family_when_the_nearest_curated_tf_agrees(monkeypatch):
    """Rv2327-like: MarR passes, ArsR SSN 56 %. Nearest curated TF MarR -> relabelled; nearest ArsR -> kept."""
    hits = [{"acc": "PF01047", "name": "MarR", "evalue": 2.3e-21, "bits": 61.8, "ga": True},
            {"acc": "PF01022", "name": "HTH_5", "evalue": 3.3e-07, "bits": 16.5, "ga": False}]
    monkeypatch.setattr(family_rule, "scan", lambda recs, **_k: {pid: hits for pid, _s in recs})
    monkeypatch.setattr(family_rule, "ssn_identity", lambda _s, fam: {"ArsR/SmtB": 0.56, "MarR/SlyA": 0.40}.get(fam))
    cand = lambda: [NS(protein_id="q", sequence="M" * 160, family="ArsR", profile="mtNmtR")]
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: ("PenR_E3VWJ7", "MarR/SlyA", 0.37, 1e-14))
    kept, changes = genome_run.confirm_families(cand())
    assert kept[0].family == "MarR" and changes[0]["action"] == "relabelled"
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: ("SrnR_Sgriseus", "ArsR/SmtB", 0.41, 1e-10))
    kept, changes = genome_run.confirm_families(cand())
    assert kept[0].family == "ArsR" and changes == []
    # closer to the other family's SSN: relabelled even when the nearest curated TF is ArsR
    monkeypatch.setattr(family_rule, "ssn_identity", lambda _s, fam: {"ArsR/SmtB": 0.56, "MarR/SlyA": 0.61}.get(fam))
    kept, changes = genome_run.confirm_families(cand())
    assert kept[0].family == "MarR"


def test_nearest_relative_decides_between_overlapping_winged_htH_signatures(monkeypatch):
    """Unknown-ArsR c1 A0A1E2SIC1: MarR_2 (37.0) and HTH_5 (35.7) both pass; nearest curated TF SrnR (ArsR,
    46 %), ArsR SSN 49 % vs MarR SSN 33 %. The classifier calls ArsR; without the relative it calls MarR."""
    hits = [{"acc": "PF12802", "name": "MarR_2", "evalue": 1e-10, "bits": 37.0, "ga": True},
            {"acc": "PF01022", "name": "HTH_5", "evalue": 3e-10, "bits": 35.7, "ga": True}]
    assert family_rule.call(hits).family == "MarR/SlyA"
    monkeypatch.setattr(family_rule, "ssn_identity", lambda _s, fam: {"ArsR/SmtB": 0.49, "MarR/SlyA": 0.33}.get(fam))
    nr = family_rule.nearest_family_call("M" * 120, hits, "MarR/SlyA", near_family="ArsR/SmtB",
                                         near_identity=0.46, near_evalue=6e-14, near_id="SrnR_Sgriseus")
    assert nr.family == "ArsR/SmtB" and "SrnR" in nr.detail
    # closer to the MarR SSN: the domain call stands
    monkeypatch.setattr(family_rule, "ssn_identity", lambda _s, fam: {"ArsR/SmtB": 0.49, "MarR/SlyA": 0.60}.get(fam))
    assert family_rule.nearest_family_call("M" * 120, hits, "MarR/SlyA", near_family="ArsR/SmtB",
                                           near_identity=0.46, near_evalue=6e-14) is None
    # a weak relative (E > 1e-3) never decides
    monkeypatch.setattr(family_rule, "ssn_identity", lambda *_a, **_k: None)
    assert family_rule.nearest_family_call("M" * 120, hits, "MarR/SlyA", near_family="ArsR/SmtB",
                                           near_identity=0.30, near_evalue=0.4) is None


def test_hth20_supports_arsr_only_through_homology():
    """EXP094: 2,642 ArsR SSN members carry HTH_20 (the ArsR-type winged HTH) and no HTH_5 hit; 99 % have an
    ArsR nearest curated TF. HTH_20 never calls ArsR alone, but stands in for the weak signature hit."""
    hits = [{"acc": "PF12840", "name": "HTH_20", "evalue": 1e-15, "bits": 52.0, "ga": True}]
    assert family_rule.call(hits).family is None
    assert family_rule.call(hits, homolog_family="ArsR/SmtB", homolog_identity=0.30).family is None
    rc = family_rule.call(hits, homolog_family="ArsR/SmtB", homolog_identity=0.55)
    assert rc.family == "ArsR/SmtB" and rc.basis == "homology" and rc.pfam_name == "HTH_20"
    # it is ArsR's only: homology to another family does not borrow it
    assert family_rule.call(hits, homolog_family="MarR/SlyA", homolog_identity=0.9).family is None


# --- The discovery prior margin (collaborator review 2026-12-04) ---------------------------------------------
# Three survey candidates kept the family of the BITACORA profile that found them although another family's
# signature domain scored far higher; their predictions used the per-protein family, but the run name and
# Table S1 `discovery_family` did not. Bits as recorded by jjr-ssn-analysis
# analysis/collaborator_review_20261204/family_trace.json.

RV3095 = ("MAVSDLSHRFEGESVGRALELVGERWTLLILREAFFGVRRFGQLARNLGIPRPTLSSRLRMLVEVGLFDRVPYSSDPERHEYRLTEAGRDLFAAIVVLMQW"
          "GDEYLPRPEGPPIKLRHHTCGEHADPRLICTHCGEEITARNVTPEPGPGFKAKLASS")              # NP_217611.1 = MxyR
VC_RS03290 = ("MLDVNLEKMERFAAKVWRKYGKEDPLAQLSFNEYDYLKVIQSAPQAIRLTDLALALEVSKPSASNMLKRLERRGLVKRVQCQSDARSQLFELTEQAELHLA"
              "SEAKVYQILAEQVAQNLSSEEAMMLDLLLGKALR")                                      # WP_000887847.1
AOT11_RS10220 = ("MSLSTHLEKMERFAAKVWRKHSKDDPILQLSFSEYDYLKVIQNAQEPIRITDLALEMEVSKPSATNMVTRLERKGLVSRAHCLHDARVKRVVLTEKAL"
                 "HYLAQEAMVYRILAEQVAGQLSDEEQQQLVSLLSKALTF")                              # WP_017419796.1
MARGIN = family_rule.DISCOVERY_PRIOR_MARGIN_BITS


def _h(acc, name, bits, ga=True, evalue=1e-10):
    return {"acc": acc, "name": name, "evalue": evalue, "bits": bits, "ga": ga}


#: case -> (profile family, real family, passing hits)
TRACE = {
    "Rv3095": ("ArsR/SmtB", "HxlR", [_h("PF01638", "HxlR", 97.8), _h("PF01022", "HTH_5", 23.7)]),
    "VC_RS03290": ("DtxR/MntR", "MarR/SlyA", [_h("PF12802", "MarR_2", 46.6), _h("PF01047", "MarR", 44.2),
                                              _h("PF01325", "Fe_dep_repress", 36.4),
                                              _h("PF09339", "HTH_IclR", 34.7)]),
    "AOT11_RS10220": ("DtxR/MntR", "MarR/SlyA", [_h("PF01047", "MarR", 46.4), _h("PF01325", "Fe_dep_repress", 40.2),
                                                 _h("PF12802", "MarR_2", 39.8), _h("PF09339", "HTH_IclR", 23.8)]),
}


def test_discovery_margin_is_three_bits():
    assert MARGIN == 3.0


@pytest.mark.parametrize("case", sorted(TRACE))
def test_discovery_prior_does_not_beat_a_clearly_better_family(case):
    prior, real, hits = TRACE[case]
    rc = family_rule.call(hits, prior=prior, prior_margin=MARGIN)
    assert rc.family == real and rc.basis == "pfam_ga"
    assert "beyond the 3-bit margin" in rc.detail and f"({prior})" in rc.detail
    # without a margin -- every per-protein caller -- the prior still wins whenever it passes, as before
    assert family_rule.call(hits, prior=prior).family == prior
    # and with no prior the best passing family wins
    assert family_rule.call(hits).family == real


def test_discovery_prior_still_wins_a_near_tie():
    """Unknown-ArsR c1 A0A1E2SIC1, a genuine ArsR member: MarR_2 37.0 bits, HTH_5 35.7 (1.3 bits apart). Found
    by an ArsR profile it keeps the ArsR name; with no prior the domains alone call MarR."""
    hits = [_h("PF12802", "MarR_2", 37.0), _h("PF01022", "HTH_5", 35.7)]
    rc = family_rule.call(hits, prior="ArsR/SmtB", prior_margin=MARGIN)
    assert rc.family == "ArsR/SmtB" and rc.pfam_name == "HTH_5" and "1.3 bits higher, within the 3-bit margin" in rc.detail
    assert family_rule.call(hits).family == "MarR/SlyA"
    # the boundary: a gap equal to the margin keeps the prior, a larger one does not
    at = [_h("PF12802", "MarR_2", 39.0), _h("PF01022", "HTH_5", 36.0)]
    assert family_rule.call(at, prior="ArsR/SmtB", prior_margin=MARGIN).family == "ArsR/SmtB"
    over = [_h("PF12802", "MarR_2", 39.5), _h("PF01022", "HTH_5", 36.0)]
    assert family_rule.call(over, prior="ArsR/SmtB", prior_margin=MARGIN).family == "MarR/SlyA"
    # a prior whose signature does not pass is not helped by the margin, and the competitor veto still applies
    weak = [_h("PF12802", "MarR_2", 37.0), _h("PF01022", "HTH_5", 36.0, ga=False)]
    assert family_rule.call(weak, prior="ArsR/SmtB", prior_margin=MARGIN).family == "MarR/SlyA"
    lrp = family_rule.scan([("lrpA", LRPA)])["lrpA"]
    assert family_rule.call(lrp, prior="ArsR/SmtB", prior_margin=MARGIN).basis == "competitor"


@pytest.mark.parametrize("prior,arsr_bits,luxr_bits,kept_family", [
    ("ArsR", 30.0, 50.0, None),
    ("LuxR_type_FixJ", 50.0, 30.0, "LuxR_type_FixJ"),
])
def test_discovery_margin_preserves_membership_when_competitor_veto_depends_on_family(
        monkeypatch, prior, arsr_bits, luxr_bits, kept_family):
    hits = [_h("PF01022", "HTH_5", arsr_bits), _h("PF00196", "GerE", luxr_bits), _h("PF04397", "LytTR", 60.0)]
    monkeypatch.setattr(family_rule, "scan", lambda *_a, **_k: {"id": hits})
    candidate = NS(protein_id="id", sequence="M" * 100, family=prior)
    kept, changes = genome_run.confirm_families([candidate], homology=False)
    if kept_family is None:
        assert kept == [] and changes[0]["action"] == "dropped"
    else:
        assert [c.family for c in kept] == [kept_family] and changes == []


@pytest.mark.parametrize("pid,seq,tag,nearest,new_tag", [
    ("NP_217611.1", RV3095, "ArsR", ("MxyR_P9WMG3", "HxlR", 1.0, 3.3e-117), "HxlR"),
    ("WP_000887847.1", VC_RS03290, "DtxR", ("PenR_E3VWJ7", "MarR/SlyA", 0.323, 2.5e-10), "MarR"),
    ("WP_017419796.1", AOT11_RS10220, "DtxR", ("MepR_Q5Y812", "MarR/SlyA", 0.272, 2.7e-09), "MarR"),
])
def test_discovery_renames_the_three_survey_candidates(monkeypatch, pid, seq, tag, nearest, new_tag):
    """The real sequences through `confirm_families` (Pfam scan included), with the nearest curated TF the
    trace found: each is relabelled to its own family. The old rule (no margin) kept the profile's name."""
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: nearest)
    monkeypatch.setattr(family_rule, "ssn_identity", lambda *_a, **_k: None)
    cand = lambda: [NS(protein_id=pid, sequence=seq, family=tag, profile="seed")]
    kept, changes = genome_run.confirm_families(cand())
    assert [c.family for c in kept] == [new_tag]
    assert changes[0]["action"] == "relabelled" and "beyond the 3-bit margin" in changes[0]["detail"]
    monkeypatch.setattr(family_rule, "DISCOVERY_PRIOR_MARGIN_BITS", None)
    kept, changes = genome_run.confirm_families(cand())
    assert [c.family for c in kept] == [tag] and changes == []


def test_discovery_keeps_a_near_tie_and_an_arsr_with_an_arsr_relative(monkeypatch):
    """The prior must still win (1) a near-tie with no homology evidence at all and (2) beyond the margin, when
    the nearest curated TF is of the profile family and the protein is no closer to the other family's SSN."""
    table = {"tie": [_h("PF12802", "MarR_2", 37.0), _h("PF01022", "HTH_5", 35.7)], "far": TRACE["Rv3095"][2]}
    monkeypatch.setattr(family_rule, "scan", lambda recs, **_k: {pid: table[pid] for pid, _s in recs})
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: None)
    monkeypatch.setattr(family_rule, "ssn_identity", lambda *_a, **_k: None)
    cands = lambda: [NS(protein_id=p, sequence="M" * 150, family="ArsR", profile="mtNmtR") for p in ("tie", "far")]
    kept, changes = genome_run.confirm_families(cands())
    assert {c.protein_id: c.family for c in kept} == {"tie": "ArsR", "far": "HxlR"}
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: ("SrnR_Sgriseus", "ArsR/SmtB", 0.55, 1e-30))
    monkeypatch.setattr(family_rule, "ssn_identity", lambda _s, fam: {"ArsR/SmtB": 0.60, "HxlR": 0.30}.get(fam))
    kept, changes = genome_run.confirm_families(cands())
    assert {c.protein_id: c.family for c in kept} == {"tie": "ArsR", "far": "ArsR"} and changes == []


def test_single_protein_family_calls_never_use_the_discovery_margin(monkeypatch):
    """Single-sequence runs (`tfop predict` -> `family_db.classify_family`) call the rule with no discovery
    margin, so the margin cannot change how they name a protein. Rv3095 is HxlR there, as before."""
    seen, real = [], family_rule.call

    def spy(hits, **kw):
        seen.append(kw.get("prior_margin"))
        return real(hits, **kw)

    monkeypatch.setattr(family_rule, "call", spy)
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: ("MxyR_P9WMG3", "HxlR", 1.0, 3.3e-117))
    monkeypatch.setattr(family_db, "_structure_axis", lambda *_a, **_k: None)
    monkeypatch.setattr(family_rule, "ssn_identity", lambda *_a, **_k: None)
    assert family_db.classify_family(RV3095).family == "HxlR"
    # nearest-relative check with an ArsR relative: the unconditional prior (no margin) decides, as before
    monkeypatch.setattr(family_db, "blastp_classify", lambda *_a, **_k: ("SrnR_Sgriseus", "ArsR/SmtB", 0.46, 6e-14))
    monkeypatch.setattr(family_rule, "ssn_identity", lambda _s, fam: {"ArsR/SmtB": 0.49, "MarR/SlyA": 0.33}.get(fam))
    hits = [_h("PF12802", "MarR_2", 37.0), _h("PF01022", "HTH_5", 35.7)]
    assert family_rule.nearest_family_call("M" * 120, hits, "MarR/SlyA", near_family="ArsR/SmtB",
                                           near_identity=0.46, near_evalue=6e-14).family == "ArsR/SmtB"
    assert seen and all(m is None for m in seen)

