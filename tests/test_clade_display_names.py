"""Reports print the manuscript's clade names next to the SSN clade id (report-only; ids stay the keys)."""
from predictor.report import clade_names as CN


def test_arsr_conocido_ids_map_to_manuscript_labels():
    assert CN.display_name("ArsR_c7") == "Rs1 · SqrR/BigR"
    assert CN.display_name("ArsR_c1") == "As1 · ecArsR"
    assert CN.display_name("ArsR_c9") == "Me3 · bsSdpR"
    assert CN.clade_label("ArsR_c2") == "Me1 · CzrA/SmtB (ArsR_c2)"


def test_every_arsr_clade_has_a_name_and_the_manuscript_labels_are_unique():
    labels = [CN._names()[f"ArsR_c{k}"]["manuscript_label"] for k in range(1, 11)]
    named = [lab for lab in labels if lab]
    assert len(named) == 9 and len(set(named)) == 9


def test_merr_and_numbered_clades_carry_their_representative():
    assert CN.display_name("MerR_4") == "MerR c4 · ecSoxR"
    assert CN.display_name("GntR_c3") == "GntR c3 · PdhR/LldR"


def test_ids_that_already_name_the_representative_or_are_unknown_stay_bare():
    assert CN.display_name("Fur_bsFur") is None
    assert CN.clade_label("Fur_bsFur") == "Fur_bsFur"
    assert CN.clade_label("NotA_clade") == "NotA_clade"
    assert CN.clade_label(None) == "unresolved"
    assert CN.clade_label("", "") == ""
