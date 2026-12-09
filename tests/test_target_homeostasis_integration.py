"""Integration checks for the post-prediction target-program annotation."""

import json
from copy import deepcopy

from predictor import pipeline
from predictor.annotate import target_homeostasis
from predictor.report import bundle_contract, outputs, render_report


def test_pipeline_passes_the_retained_evidence_and_leaves_the_dossier_unchanged(monkeypatch):
    snapshot = {"status": "recorded", "annotations": []}
    records = [{"first_gene": "zntA", "strand": "+", "genes": ["zntA"], "site": [10, 26], "qvalue": 0.02}]
    inducers = {"top": "Zn2+", "chemistry_snapshot": snapshot}
    dossier = {"tf_locus": [100, 200, "+"], "regulon": records, "per_hit_regulation": [], "inducers": inducers,
               "operators": {"primary": {"sequence": "AGTC"}}}
    ctx = object()
    before = deepcopy(dossier)

    def annotate(got_ctx, *, tf_locus, regulon, inducers):
        assert got_ctx is ctx
        assert tf_locus == [100, 200, "+"]
        assert regulon is records
        assert inducers["chemistry_snapshot"] is snapshot
        return {"program": "resistance"}

    monkeypatch.setattr(target_homeostasis, "annotate_target_homeostasis", annotate)
    assert pipeline._annotate_target_homeostasis(ctx, dossier, verbose=False) == {"program": "resistance"}
    assert dossier == before


def test_a_failing_annotation_is_recorded_and_does_not_fail_the_prediction(monkeypatch):
    def fail(*args, **kwargs):
        raise ValueError("synthetic annotation failure")

    monkeypatch.setattr(target_homeostasis, "annotate_target_homeostasis", fail)
    dossier = {"tf_locus": [100, 200, "+"], "regulon": [], "inducers": {}}
    annotation = pipeline._annotate_target_homeostasis(None, dossier, verbose=False)
    assert annotation["status"] == "unavailable" and annotation["reason"] == "ValueError"
    assert annotation["program"] == "undetermined"
    html = render_report.build_html({"dossier": {"tf_id": "test", "target_homeostasis": annotation}}, {})
    assert "target-program annotation was unavailable" in html


def test_bundle_serialises_and_renders_both_routes(tmp_path, monkeypatch):
    annotation = {
        "schema_version": 3, "status": "annotated", "program": "both", "basis": "regulon+local",
        "effector_call": "Mn2+", "regulon_program": "resistance", "local_program": "acquisition",
        "cargo_check": "mixed",
        "functions": [{"function": "uptake", "label": "Uptake", "class": "acquisition", "genes": ["znuA"],
                       "families": ["ABC importer"]},
                      {"function": "efflux", "label": "Efflux", "class": "resistance", "genes": ["export<&>"],
                       "families": ["MntP manganese exporter"]}],
        "cargo_differs": [{"gene": "znuA", "cargo": ["zinc"], "function": "uptake"}],
        "regulon_targets": [{"gene": "export<&>", "locus_tag": "l1", "product": "Mn(2(+)) exporter",
                             "program": "resistance", "function": "efflux", "function_label": "Efflux",
                             "family": "MntP manganese exporter", "direction": "out", "cargo": ["manganese"],
                             "cargo_relation": "same_element", "regulon_rank": 2, "regulon_qvalue": 0.02}],
        "local_targets": [{"gene": "znuA", "locus_tag": "l2", "product": "zinc ABC transporter substrate-binding protein",
                           "program": "acquisition", "function": "uptake", "function_label": "Uptake",
                           "family": "ABC importer", "direction": "in", "cargo": ["zinc"],
                           "cargo_relation": "differs", "context": "divergent"}],
        "local_genes": [{"gene": "znuA", "locus_tag": "l2", "context": "divergent",
                         "product": "zinc ABC transporter substrate-binding protein", "function": "uptake"},
                        {"gene": "yciX", "locus_tag": "l3", "context": "divergent",
                         "product": "hypothetical protein", "function": None}],
        "regulon_excluded": [{"gene": "moaA", "cargo": ["molybdenum"]}],
        "regulon_operons": [{"rank": 1, "genes": [{"gene": "abcD", "product": "sugar kinase", "reported": False}]},
                            {"rank": 2, "genes": [{"gene": "export<&>", "product": "Mn(2(+)) exporter",
                                                   "reported": True}]}],
    }
    regulon = [{"first_gene": "abcD", "strand": "+", "genes": ["abcD"], "site": [1, 17], "qvalue": 0.01, "tier": 3},
               {"first_gene": "export<&>", "strand": "+", "genes": ["export<&>"], "site": [40, 56], "qvalue": 0.02,
                "tier": 3}]
    legacy = {"tf_id": "example", "family": "Fur", "inducers": {"top": "Mn2+"}, "regulon": regulon}
    assert "What this regulator regulates" not in render_report.build_html({"dossier": legacy}, {})
    primary = {"source": "test", "sequence": "AGTC", "score": 1.0, "provenance": {}, "status": "test"}
    operators = {"primary": primary, "ranked": [primary], "candidates": []}
    monkeypatch.setattr(render_report, "_gen_figures", lambda *args: {})
    bundle = outputs.write_stage_a({**legacy, "target_homeostasis": annotation}, operators=operators, root=tmp_path)
    saved = json.loads((bundle / "dossier.json").read_text(encoding="utf-8"))
    assert saved["target_homeostasis"] == annotation
    assert saved["inducers"] == legacy["inducers"]
    assert bundle_contract.validate_files(bundle) == []
    report = (bundle / "REPORT.html").read_text(encoding="utf-8")
    assert "What this regulator regulates" in report
    assert "Acquisition and resistance" in report
    assert "Proposed regulon</b> · Resistance" in report and "Local operon</b> · Acquisition" in report
    assert "Operon 2, q = 0.020" in report and "Divergent operon" in report
    assert "hypothetical protein" in report                       # every local gene, with its product
    assert "Cargo differs from the call (Mn2+)" in report and "znuA (zinc)" in report
    assert "Not reported: 1 metal-handling gene(s)" in report and "do not name the called element" in report
    assert "sugar kinase" in report and "operon genes and products" in report
    assert "export&lt;&amp;&gt;" in report and "export<&>" not in report


def test_not_applicable_is_stated_in_the_report():
    record = {"status": "not_applicable", "program": "not_applicable"}
    html = render_report.build_html({"dossier": {"tf_id": "t", "target_homeostasis": record}}, {})
    assert "effector call is not a metal" in html
    assert "What this regulator regulates" in html


def test_live_reconstruct_gathered_regulon_serializes_and_annotates_metal_target():
    """Unmocked regression test: _reconstruct_gathered_regulon must return JSON-serializable operon dicts."""
    import numpy as np
    from predictor.signals.motif_rescan import Gene, GenomeContext

    motif = "ACTAGACAGTGTCTAGT"
    # Build a 4000-bp synthetic genome with a clean intergenic copy of the motif upstream of zntA.
    rng = np.random.default_rng(42)
    bases = np.array(list("ACGT"))
    seq = list("".join(rng.choice(bases, size=4000)))
    seq[2400:2400 + len(motif)] = list(motif)
    genome_seq = "".join(seq)
    ctx = GenomeContext(
        accession="SYNTH_001",
        sequence=genome_seq,
        genes=[
            Gene(name="zntR", locus_tag="SYN_0001", protein_id="WP_000001.1",
                 start=200, end=600, strand="+", product="MerR family transcriptional regulator"),
            Gene(name="zntA", locus_tag="SYN_0002", protein_id="WP_000002.1",
                 start=2460, end=3400, strand="+", product="zinc-exporting P-type ATPase ZntA"),
        ],
    )
    b2i = {"A": 0, "C": 1, "G": 2, "T": 3}
    pwm = np.full((4, len(motif)), 0.01, dtype=float)
    for j, ch in enumerate(motif):
        pwm[b2i[ch], j] = 0.97
    dossier = {
        "tf_id": "SYNTH_ZntR",
        "tf_locus": [200, 600, "+"],
        "regulon": [],
        "inducers": {"top": "Zn2+", "sensor_class": "metal"},
        "multi_source_logos": {"gathered": {"pwm": pwm.tolist()}},
        "operators": {"primary": {"source": "conservation_natural", "sequence": motif,
                                  "provenance": {"start": 2400, "end": 2400 + len(motif)}},
                      "ranked": [{"source": "conservation_natural", "sequence": motif}]},
    }
    rec = pipeline._annotate_target_homeostasis(ctx, dossier, verbose=False)
    assert rec["status"] == "annotated"
    assert rec["reconstructed_program"] == "resistance"
    assert any(t["gene"] == "zntA" for t in rec["reconstructed_targets"])
    assert isinstance(dossier["regulon_reconstructed"], list)
    assert all(isinstance(o, dict) and "site" in o for o in dossier["regulon_reconstructed"])
    # Must be strictly JSON-serializable (outputs.write_stage_a dumps dossier directly).
    json.dumps(dossier)
    json.dumps(rec)
