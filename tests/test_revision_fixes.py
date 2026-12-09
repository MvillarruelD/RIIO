"""Regression tests for the 2026-12-07 full-revision code & packaging fixes."""
from __future__ import annotations

from predictor import resources
from predictor.report import outputs


def test_write_homologs_prefers_expanded_over_pre_msa(tmp_path):
    dossier = {
        "homolog_regions": {
            "pre_msa": ["ACGTACGT"],
            "expanded": ["ACGTACGT", "TTTTAAAA", "CCCCGGGG"],
        }
    }
    n = outputs.write_homologs(dossier, tmp_path)
    assert n == 3
    fasta = (tmp_path / "homolog_promoters.fasta").read_text(encoding="utf-8")
    assert fasta.count(">homolog_promoter_") == 3
    assert "CCCCGGGG" in fasta


def test_regulon_error_sentinel_not_counted_as_operon():
    reg = [{"error": "scan failed"}]
    assert outputs.valid_regulon_operons(reg) == []
    assert outputs.regulon_error(reg) == "scan failed"
    ledger = outputs._stage_ledger(
        {"tf_id": "X", "regulon": reg},
        {"query": {"length": 100}, "genome": {"gene_count": 10}},
    )
    reg_stage = next(s for s in ledger if s["stage"] == "regulon")
    assert reg_stage["status"] == "error"
    assert "scan failed" in reg_stage["result"]


def test_output_path_honors_runtime_env_override(monkeypatch, tmp_path):
    target = tmp_path / "custom_out"
    monkeypatch.setenv("PREDICTOR_OUTPUT_DIR", str(target))
    assert resources.output_path("jobs") == target.resolve() / "jobs"
    assert outputs.job_path("demo_tf") == target.resolve() / "jobs" / "demo_tf"


def test_prepare_local_proteome_overwrites_existing_on_windows(tmp_path):
    from predictor.genome_run import prepare_local
    src = tmp_path / "in.faa"
    src.write_text(">p1\n" + "M" * 60 + "\n", encoding="utf-8")
    out = tmp_path / "run"
    (out / "inputs").mkdir(parents=True)
    (out / "inputs" / "proteome.faa").write_text("stale\n", encoding="utf-8")
    fna, gff = prepare_local(src, None, None, None, out)
    assert fna == out / "inputs" / "proteome.faa"
    assert gff is None
    assert ">p1" in fna.read_text(encoding="utf-8")


def test_iupac_ion_formatting_and_af3_compatibility():
    from predictor.effector import inducer_vocab as iv
    from predictor.structure import af3_export, af3_jobset

    assert iv.format_ion_iupac("Zn2+") == "Zn(II)"
    assert iv.format_ion_iupac("Cu+") == "Cu(I)"
    assert iv.format_ion_iupac("As(III)") == "As(III)"
    assert iv.format_ion_iupac("MoO42-") == "MoO4(2-)"
    assert iv.format_ion_iupac("Zn2+/Cd2+") == "Zn(II)/Cd(II)"

    # AF3 export and jobset accept both charge and IUPAC oxidation-state spellings
    # (AF3 Server accepts only MG/ZN/CL/CA/NA/MN/K/FE/CU/CO; surrogates map accordingly)
    assert af3_export.map_effector_to_ion("Zn(II)") == "ZN"
    assert af3_export.map_effector_to_ion("Cd(II)") == "ZN"
    assert af3_export.map_effector_to_ion("As(III)") == "ZN"
    assert af3_export.map_effector_to_ion("Cu(I)") == "CU"
    assert af3_export.map_effector_to_ion("Copper") == "CU"
    assert af3_export.map_effector_to_ion("Fe(II)") == "FE"
    assert af3_export.map_effector_to_ion("Au(I)") == "CU"
    assert af3_export.map_effector_to_ion("Ag(I)") == "CU"
    assert "Au+" in af3_jobset.METALS and "Ag+" in af3_jobset.METALS


def test_unresolved_metal_label_matches_shortlist_chemistry():
    from predictor.effector import inducer as IND
    from predictor.schema import InducerCall

    cu_au = IND._finalize(
        [InducerCall("ssn_cluster", "Cu+", 0.9, "metal", candidates=("Cu+", "Au(I)"), mixture_kind="unresolved")],
        True, sensor_class="metal",
    )
    assert cu_au.top == "monovalent metal (ion unresolved)"
    assert cu_au.sensor_class == "metal"

    as_sb = IND._finalize(
        [InducerCall("ssn_cluster", "As(III)", 0.9, "metal", candidates=("As(III)", "antimonite"), mixture_kind="unresolved")],
        True, sensor_class="metal",
    )
    assert as_sb.top == "metalloid (ion unresolved)"
    assert as_sb.sensor_class == "metal"

    co_fe = IND._finalize(
        [InducerCall("ssn_cluster", "Fe2+", 0.9, "metal", candidates=("Cobalt", "Fe2+"), mixture_kind="unresolved")],
        True, sensor_class="metal",
    )
    assert co_fe.top == "divalent metal (ion unresolved)"


def test_target_homeostasis_shortlist_scope_and_stored_class():
    from predictor.annotate import target_homeostasis as th

    mode, allowed = th.call_scope("metalloid (ion unresolved)", candidates=("As(III)", "antimonite"))
    assert mode == "shortlist" and allowed == frozenset({"arsenic", "antimony"})
    assert th.cargo_relation(("arsenic",), (mode, allowed)) == "same_element"

    mode2, allowed2 = th.call_scope("monovalent metal (ion unresolved)", candidates=("Cu+", "Au(I)"))
    assert mode2 == "shortlist" and allowed2 == frozenset({"copper", "gold"})
    assert th.cargo_relation(("gold",), (mode2, allowed2)) == "same_element"

    # Stored sensor_class takes precedence even when top is present or absent (P14)
    assert th.effector_class_of({"top": "some_novel_ligand", "sensor_class": "metal"}) == "metal"
    assert th.effector_class_of({"top": None, "sensor_class": "redox"}) == "redox"


def test_gui_support_inducer_class_delegates_to_stored_sensor_class():
    from predictor import gui_support

    assert gui_support.inducer_class(None, "metal", has_stored=True) == "metal"
    assert gui_support.inducer_class(None, "redox", has_stored=True) == "redox"
    assert gui_support.inducer_class("monovalent metal (ion unresolved)") == "metal"
    assert gui_support.inducer_class("metalloid (ion unresolved)") == "metal"


def test_anchor_set_agreement_computes_consensus_share():
    from predictor.annotate.family_kb import Anchor, AnchorSet

    anchors = (
        Anchor(accession="P1", name="a", organism="org", inducer="Zn2+", evidence_grade="literature"),
        Anchor(accession="P2", name="b", organism="org", inducer="Zn(II)", evidence_grade="literature"),
        Anchor(accession="P3", name="c", organism="org", inducer="Zn2+", evidence_grade="literature"),
        Anchor(accession="P4", name="d", organism="org", inducer="Cd2+", evidence_grade="literature"),
    )
    aset = AnchorSet("ArsR_test", 4, 4, 2, "Zn2+", True, "conflicted", anchors)
    assert aset.agreement == 0.75


def test_kb_zur_structural_metal_and_clean_meta():
    import pytest
    from predictor import kb_db

    if not kb_db.available():
        pytest.skip("riio_kb.sqlite not present")
    meta = kb_db.meta()
    for val in meta.values():
        assert "matia" not in str(val) and "C:\\Users\\" not in str(val)
    blobs = kb_db.family_kb_blobs()
    fur = blobs["Fur"]["clusters"]
    for zur in ("Fur_bsZur", "Fur_ecZur", "Fur_mtFurB", "Fur_mtZur", "Fur_scZur"):
        assert fur[zur].get("structural_metal") == "Zn2+", f"{zur} missing structural_metal"
    assert "structural-only" in fur["Fur_baMur"]["confidence_tier"]
    assert "regulatory Fe2+" in fur["Fur_ecFur"]["confidence_tier"]


def test_operators_confidence_and_secondary_distinct():
    from predictor.report import operators as OPS

    doss = {
        "family": "ArsR/SmtB",
        "rescan": {"hits": [
            {"accession": "NC_1", "start": 100, "end": 120, "strand": "+", "dyad": 110,
             "score": 11.2, "seq": "ACGTACGTACGTACGTACGT", "generator": "rescan_tier1"},
            {"accession": "NC_1", "start": 105, "end": 125, "strand": "+", "dyad": 115,
             "score": 10.5, "seq": "CGTACGTACGTACGTACGTA", "generator": "rescan_tier1"},
            {"accession": "NC_1", "start": 900, "end": 920, "strand": "-", "dyad": 910,
             "score": 8.4, "seq": "TTTTAAAACCCCGGGGTTTT", "generator": "rescan_tier3"},
        ]},
        "neighborhood": {"window": [0, 500]},
        "genomic_logo": {"consensus": "ACGTACGTACGTACGTACGT", "total_ic": 20.0, "n_kept": 3, "n_hits": 3},
        "designed_operator": {"sequence": "ACGTACGTACGTACGTACGT", "method": "logo"},
        "literature_seed_candidates": [{"start": 102, "end": 118, "score": 9.0}],
    }
    out = OPS.build_operators(doss)
    assert out["primary"]["sequence"] == "ACGTACGTACGTACGTACGT"
    assert out["primary"]["confidence"] == "moderate (proximal+family-pwm)"
    assert out["secondary_distinct"]["sequence"] == "TTTTAAAACCCCGGGGTTTT"

    doss["gathered_motif_top_hit"] = {"start": 100, "end": 120, "strand": "+", "score": 12.0}
    out2 = OPS.build_operators(doss)
    assert out2["primary"]["confidence"] == "high (gathered-motif-agrees)"


def test_genome_scan_length_advisory_flags_without_filtering():
    from predictor.annotate.genome_scan import length_advisory

    flag_ok, note_ok = length_advisory("ArsR/SmtB", 118)
    assert not flag_ok and note_ok == ""

    flag_long, note_long = length_advisory("ArsR/SmtB", 425)
    assert flag_long and "425 aa" in note_long

    flag_short, note_short = length_advisory("Fur", 35)
    assert flag_short and "35 aa" in note_short


def test_sqrr_persulfide_gate_distinguishes_rss_from_metal_arsr():
    from predictor.effector import inducer as IND
    from predictor.schema import InducerCall
    from predictor.structure import metal_site as MS

    # Synthetic SqrR/YgaV-like sequence: 100 aa, Cys31 and Cys98 (sep=67, c2_frac=0.98), no ArsR metal site
    sqrr_seq = "M" + "A" * 29 + "C" + "A" * 66 + "C" + "A" * 2
    assert MS.sqrr_persulfide_site(sqrr_seq) is not None
    cls, why = MS.inducer_class(sqrr_seq, "ArsR/SmtB")
    assert cls == "redox" and "persulfide" in why

    # Blind unclustered SqrR -> redox class-level RSS call
    blind = IND._finalize([], False, sensor_class=cls, class_reason=why)
    assert blind.sensor_class == "redox"
    assert blind.top == "persulfide / reactive sulfur species (redox)"

    # Clustered ArsR_c7 sensor keeps its named 'persulfide' headline with sensor_class='redox'
    clustered = IND._finalize(
        [InducerCall("ssn_cluster", "persulfide", 0.9, "redox")],
        False, sensor_class=cls, class_reason=why,
    )
    assert clustered.sensor_class == "redox" and clustered.top == "persulfide"

    # Metal ArsR with alpha3 ELCVCDLCTAL (3-Cys As(III) site) + extra Cys at sep 66 stays metal
    arsr_metal = "M" + "A" * 26 + "ELCVCDLCTAL" + "A" * 57 + "C" + "A" * 4
    cls_m, _ = MS.inducer_class(arsr_metal, "ArsR/SmtB")
    assert cls_m == "metal"


def test_gui_iupac_shortlist_and_wsl_browser(monkeypatch):
    from predictor.effector.inducer_vocab import format_ion_iupac
    from predictor import gui
    assert format_ion_iupac("metal-ion shortlist: Cu+ or Au(I)") == "metal-ion shortlist: Cu(I) or Au(I)"
    assert format_ion_iupac("Zn2+ or Cd2+") == "Zn(II) or Cd(II)"

    # On WSL2, _open_when_ready must prefer Windows browser interop over Linux gio/webbrowser
    launched = []
    monkeypatch.setenv("WSL_DISTRO_NAME", "Ubuntu")
    monkeypatch.setattr(
        gui.socket, "create_connection",
        lambda *a, **k: type("C", (), {"__enter__": lambda s: s, "__exit__": lambda *a: None})(),
    )
    monkeypatch.setattr(gui.shutil, "which", lambda name: "/usr/bin/explorer.exe" if name == "explorer.exe" else None)
    monkeypatch.setattr(gui.subprocess, "run", lambda cmd, **k: launched.append(cmd))
    monkeypatch.setattr(gui.webbrowser, "open", lambda url: launched.append(["webbrowser", url]) or True)
    gui._open_when_ready("http://localhost:8501", "localhost", 8501, timeout=1.0)
    assert launched == [["explorer.exe", "http://localhost:8501"]]
