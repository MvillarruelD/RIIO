"""What metal sensors regulate: gene rules, the two evidence routes and the regulator-level summary."""

from copy import deepcopy

import pytest

from predictor.annotate.target_homeostasis import (
    FUNCTIONS,
    RULES,
    annotate_target_homeostasis,
    call_scope,
    cargo_of,
    cargo_relation,
    classify_gene,
    effector_class_of,
    effector_elements,
)
from predictor.signals.motif_rescan import Gene, GenomeContext


def _gene(start, name, product, *, strand="+", locus=None):
    return Gene(start, start + 80, strand, name, name + ".1", product, locus or "locus_" + name)


def _operon(first, genes, site_start, qvalue=0.02, strand="+"):
    return {"first_gene": first, "strand": strand, "genes": genes, "site": [site_start, site_start + 16],
            "qvalue": qvalue, "tier": 3}


def _annotation(gene, equation, direction=None):
    comments = [{
        "commentType": "CATALYTIC ACTIVITY",
        "reaction": {"name": equation, "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:25792"}]},
        "physiologicalReactions": [{"directionType": direction}] if direction else [],
    }]
    return {"protein_id": gene.protein_id, "entry": {"comments": comments}}


def _run(genes, tf=None, regulon=(), entries=(), offsets=None, call="Zn2+", reconstructed=()):
    ctx = GenomeContext("SYN", "N" * 16000, genes, contig_offsets=offsets or {})
    return annotate_target_homeostasis(
        ctx, tf_locus=(tf.start, tf.end, tf.strand) if tf else None, regulon=list(regulon),
        reconstructed=list(reconstructed),
        inducers={"top": call, "chemistry_snapshot": {"annotations": list(entries)}})


# --------------------------------------------------------------------------- gene rules
@pytest.mark.parametrize("product, name, function, rule, direction", [
    # resistance: efflux families
    ("heavy metal translocating P-type ATPase", "", "efflux", "p1b_atpase", "out"),
    ("copper-exporting P-type ATPase CopA", "copA", "efflux", "p1b_atpase", "out"),
    ("Zn(II)/Cd(II)/Pb(II) translocating P-type ATPase ZntA", "zntA", "efflux", "p1b_atpase", "out"),
    ("cation diffusion facilitator family transporter", "", "efflux", "cdf", "out"),
    # the mycobacterial Ctp ATPases: no metal word in the product, so only the Ctp rule reaches them
    ("cation transporter ATPase G", "ctpG", "efflux", "ctp_atpase", "out"),
    ("cation-transporter P-type ATPase B", "ctpB", "efflux", "ctp_atpase", "out"),
    ("metal cation transporting ATPase H", "ctpH", "efflux", "ctp_atpase", "out"),
    ("copper/silver export system RND permease", "", "efflux", "hme_rnd", "out"),
    ("multidrug efflux RND transporter permease subunit MdsB", "mdsB", "efflux", "rnd_multidrug", "out"),
    ("arsenite/antimonite:H(+) antiporter", "arsB", "efflux", "arsenical_transport", "out"),
    ("organoarsenical effux MFS transporter ArsJ", "arsJ", "efflux", "arsenical_transport", "out"),
    ("nickel/cobalt efflux protein RcnA", "rcnA", "efflux", "rcn", "out"),
    ("periplasmic protein involved in Ni/Co export", "rcnB", "efflux", "rcn", "out"),
    ("Mn(2(+)) exporter", "mntP", "efflux", "mntp", "out"),
    ("iron efflux ABC transporter permease subunit FetB", "fetB", "efflux", "fet", "out"),
    ("zinc exporter", "", "efflux", "explicit_efflux", "out"),
    # resistance: detoxification, chaperones, sequestration, storage
    ("arsenate reductase (glutaredoxin)", "arsC", "detoxification", "arsenate_reductase", None),
    ("arsenite methyltransferase", "arsM", "detoxification", "arsenite_methyltransferase", None),
    # the ArsJ route's GAPDH: a dehydrogenase, which the not-homeostasis veto would otherwise take
    ("ArsJ-associated glyceraldehyde-3-phosphate dehydrogenase", "", "detoxification", "arsj_gapdh", None),
    ("mercuric reductase", "merA", "detoxification", "mercuric_reductase", None),
    ("alkylmercury lyase", "merB", "detoxification", "organomercurial_lyase", None),
    ("mercuric transport protein MerT", "merT", "detoxification", "mer_transport", "in"),
    ("multicopper oxidase CueO", "cueO", "detoxification", "copper_oxidase", None),
    ("gold resistance metallochaperone GolB", "golB", "chaperone", "metallochaperone", None),
    ("heavy metal-associated domain-containing protein", "", "chaperone", "metallochaperone", None),
    ("copper-binding metallothionein MymT", "mymT", "sequestration", "metallothionein", None),
    ("bacterioferritin", "bfr", "storage", "iron_storage", None),
    ("putative ferritin-like protein", "ftnB", "storage", "ftnb", None),
    ("copper resistance protein", "", "resistance_unspecified", "metal_resistance", None),
    # acquisition: importers, siderophores, TonB, heme
    ("zinc ABC transporter substrate-binding protein ZnuA", "znuA", "uptake", "abc_importer", "in"),
    ("metal ABC transporter solute-binding protein, Zn/Mn family", "", "uptake", "abc_importer", "in"),
    ("molybdenum ABC transporter ATP-binding protein ModC", "modC", "uptake", "abc_importer", "in"),
    ("Nramp family divalent metal transporter", "", "uptake", "nramp", "in"),
    ("Fe(2+) transporter permease subunit FeoB", "feoB", "uptake", "feo", "in"),
    ("HoxN/HupN/NixA family nickel/cobalt transporter", "", "uptake", "nicot", "in"),
    ("Mn(2(+)):H(+) symporter", "mntH", "uptake", "nramp", "in"),
    ("hemin uptake protein HemP", "hemP", "uptake", "explicit_uptake", "in"),
    ("TonB-dependent siderophore receptor", "", "uptake", "siderophore_receptor", "in"),
    ("TonB-dependent receptor", "", "uptake", "tonb_receptor", "in"),
    ("Fe(3+)-hydroxamate ABC transporter permease FhuB", "fhuB", "uptake", "siderophore_abc", "in"),
    ("heme/hemin ABC transporter substrate-binding protein", "", "uptake", "heme_abc_sbp", "in"),
    ("Ton complex subunit TonB", "tonB", "energy_coupling", "tonb_system", None),
    ("Ton complex subunit ExbB", "exbB", "energy_coupling", "tonb_system", None),
    ("ExbD/TolR family protein", "", "energy_coupling", "tonb_system", None),
    ("salmochelin/enterobactin export ABC transporter IroC", "iroC", "siderophore", "siderophore_export", "out"),
    ("enterobactin synthase component B", "entB", "siderophore", "siderophore_synthesis", None),
    ("2,3-dihydro-2,3-dihydroxybenzoate dehydrogenase", "entA", "siderophore", "siderophore_synthesis", None),
    ("phosphopantetheinyl transferase EntD", "entD", "siderophore", "siderophore_synthesis", None),
    ("peptide synthetase", "mbtE", "siderophore", "siderophore_synthesis", None),
    ("ferric enterobactin esterase", "fes", "siderophore", "siderophore_processing", None),
    ("heme-degrading monooxygenase", "", "iron_release", "heme_degradation", None),
    # other and unresolved
    ("molybdenum cofactor biosynthesis protein MoaA", "moaA", "cofactor", "moco_biosynthesis", None),
    ("hydrogenase maturation nickel metallochaperone HypA", "hypA", "cofactor", "nickel_maturation", None),
    ("zinc transporter ZntB", "zntB", "transport_unresolved", "transport_unresolved", None),
    ("heme ABC transporter permease", "", "transport_unresolved", "heme_abc_other", None),
])
def test_rule_table_classifies_by_family(product, name, function, rule, direction):
    hit = classify_gene(product, name)
    assert (hit["function"], hit["rule"], hit["direction"]) == (function, rule, direction)
    assert hit["program"] == FUNCTIONS[function][1] and hit["family"]


@pytest.mark.parametrize("product, name", [
    ("ferric uptake regulation protein FurA", "furA"),     # a Fur paralogue, not an uptake system
    ("zinc uptake regulation protein", "zur"),
    ("Au(I) sensor transcriptional regulator GolS", "golS"),
    ("heavy metal sensor histidine kinase", ""),
    ("Cd(II)/Pb(II)-sensing metalloregulatory transcriptional regulator CmtR", "cmtR"),
    ("K(+) transporting P-type ATPase subunit KdpB", "kdpB"),
    ("cytochrome c biogenesis heme-transporting ATPase CcmA", "ccmA"),
    ("M48 family metallopeptidase", ""),
    ("zinc-dependent alcohol dehydrogenase", ""),
    ("ferritin-like domain-containing protein", ""),
    ("TonB-dependent vitamin B12 receptor", "btuB"),   # cobalamin, not metal homeostasis
    ("polysaccharide co-polymerase family protein FepE", "fepE"),   # O-antigen chain length
    ("esterase family protein", ""),                   # generic annotation
    ("nicotinamide riboside transporter", ""),         # NiCoT must not match "nicotin-"
    ("nicotinate phosphoribosyltransferase", ""),
    ("IncQ-type mobilization protein MobB", ""),       # plasmid Mob, not molybdenum cofactor Mob
    ("MobA/MobL family protein", ""),
    ("MobF family relaxase", ""),
    ("isochorismate synthase MenF", "menF"),           # menaquinone, not siderophore
])
def test_non_homeostasis_genes_and_regulators_are_not_targets(product, name):
    assert classify_gene(product, name) is None


def test_rule_keys_are_unique_and_functions_known():
    keys = [rule.key for rule in RULES]
    assert len(keys) == len(set(keys))
    assert {rule.function for rule in RULES} <= set(FUNCTIONS) | {"none"}
    assert set(FUNCTIONS) <= {rule.function for rule in RULES}


def test_cargo_and_effector_elements():
    assert cargo_of("Zn(2(+))/Cd(2(+))/Pb(2(+)) exporting P-type ATPase") == ("cadmium", "lead", "zinc")
    assert cargo_of("Nramp family divalent metal transporter") == ("metal",)
    assert cargo_of("periplasmic protein involved in Ni/Co export") == ("cobalt", "nickel")
    assert cargo_of("Fe/S cluster protein") == ()
    assert cargo_of("CoA-transferase subunit") == ()
    assert effector_elements("Zn2+") == ("zinc",)
    assert effector_elements("Co2+/Ni2+") == ("cobalt", "nickel")
    assert effector_elements("Cd(II)") == ("cadmium",)
    assert effector_elements("As(III)") == ("arsenic",)
    assert effector_elements("molybdate") == ("molybdenum",)
    assert effector_elements("divalent metal (ion unresolved)") == ()


def test_cargo_relation_to_the_call():
    assert cargo_relation(["zinc"], call_scope("Zn2+")) == "same_element"
    assert cargo_relation(["copper"], call_scope("Cd(II)")) == "differs"
    assert cargo_relation(["metal"], call_scope("Cd(II)")) == "generic"
    assert cargo_relation([], call_scope("Cd(II)")) == "unstated"
    assert cargo_relation(["copper"], call_scope("divalent metal (ion unresolved)")) == "class_compatible"
    assert cargo_relation(["molybdenum"], call_scope("divalent metal (ion unresolved)")) == "differs"
    assert cargo_relation(["arsenic"], call_scope(None)) == "class_compatible"
    assert cargo_relation(["magnesium"], call_scope(None)) == "differs"


def test_effector_class_follows_the_stored_call():
    assert effector_class_of({"top": "Zn2+"}) == "metal"
    assert effector_class_of({"top": None, "sensor_class": "metal"}) == "metal"
    assert effector_class_of({"top": "formaldehyde"}) == "organic"
    assert effector_class_of({}) == "undetermined"


# --------------------------------------------------------------------------- routes and summary
def test_routes_stay_separate_and_the_class_is_their_union():
    tf = _gene(5000, "tf", "transcriptional regulator")
    nikA = _gene(5100, "nikA", "Ni(2(+)) ABC transporter periplasmic binding protein")
    nikB = _gene(5200, "nikB", "Ni(2(+)) ABC transporter membrane subunit")
    rcnA = _gene(9000, "rcnA", "Ni(2(+))/Co(2(+)) exporter")
    result = _run([tf, nikA, nikB, rcnA], tf, [_operon("rcnA", ["rcnA"], 8800, 0.3)], call="Ni2+")

    assert result["status"] == "annotated"
    assert result["local_program"] == "acquisition"
    assert result["regulon_program"] == "resistance"
    assert result["program"] == "both" and result["basis"] == "regulon+local"
    assert [(g["gene"], g["context"], g["function"]) for g in result["local_genes"]] == [
        ("nikA", "cotranscribed", "uptake"), ("nikB", "cotranscribed", "uptake")]
    regulon = result["regulon_targets"][0]
    assert (regulon["gene"], regulon["regulon_rank"], regulon["regulon_qvalue"]) == ("rcnA", 1, 0.3)
    assert regulon["family"] == "RcnAB nickel/cobalt export" and regulon["cargo_relation"] == "same_element"
    assert [f["function"] for f in result["functions"]] == ["uptake", "efflux"]
    assert result["summary"] == "Uptake: nikA, nikB; Efflux: rcnA"
    assert result["cargo_check"] == "agrees"
    assert result["regulon_operons"][0]["genes"] == [
        {"gene": "rcnA", "locus_tag": "locus_rcnA", "product": "Ni(2(+))/Co(2(+)) exporter",
         "function": "efflux", "reported": True}]


def test_regulon_genes_must_relate_to_the_call():
    tf = _gene(5000, "tf", "transcriptional regulator")
    copA = _gene(9000, "copA", "copper-translocating P-type ATPase")
    moaA = _gene(12000, "moaA", "molybdenum cofactor biosynthesis protein MoaA")
    nramp = _gene(14000, "mntH", "Nramp family divalent metal transporter")
    regulon = [_operon("copA", ["copA"], 8800), _operon("moaA", ["moaA"], 11800),
               _operon("mntH", ["mntH"], 13800)]
    result = _run([tf, copA, moaA, nramp], tf, regulon, call="Cd(II)")
    assert result["regulon_targets"] == []
    assert [(e["gene"], e["reason"]) for e in result["regulon_excluded"]] == [
        ("copA", "cargo is another element"), ("moaA", "cargo is another element"),
        ("mntH", "cargo is only a generic metal word")]
    assert result["regulon_operons"][0]["genes"][0]["reported"] is False
    copper = _run([tf, copA, moaA, nramp], tf, regulon, call="Cu+")
    assert [t["gene"] for t in copper["regulon_targets"]] == ["copA"]
    divalent = _run([tf, copA, moaA, nramp], tf, regulon, call="divalent metal (ion unresolved)")
    assert divalent["regulon_targets"] == []                  # a class-level call reports no distant gene
    assert {e["reason"] for e in divalent["regulon_excluded"]} == {
        "class-level call", "cargo is another element", "cargo is only a generic metal word"}


def test_regulon_operon_partners_of_a_gene_naming_the_element_are_reported():
    tf = _gene(5000, "tf", "transcriptional regulator")
    sbp = _gene(9000, "", "metal ABC transporter solute-binding protein, Zn/Mn family", locus="sbp")
    atp = _gene(9100, "", "metal ABC transporter ATP-binding protein", locus="atp")
    perm = _gene(9200, "", "metal ABC transporter permease", locus="perm")
    cop = _gene(9300, "copZ", "copper chaperone CopZ")
    lone = _gene(12000, "", "heavy metal translocating P-type ATPase", locus="lone")
    regulon = [_operon("sbp", ["sbp", "atp", "perm", "copZ"], 8800), _operon("lone", ["lone"], 11800)]
    result = _run([tf, sbp, atp, perm, cop, lone], tf, regulon, call="Zn2+")
    assert [(t["gene"], t["regulon_link"]) for t in result["regulon_targets"]] == [
        ("sbp", "names the called element"),
        ("atp", "operon partner of a gene naming the called element"),
        ("perm", "operon partner of a gene naming the called element")]
    assert [(e["gene"], e["reason"]) for e in result["regulon_excluded"]] == [
        ("copZ", "cargo is another element"), ("lone", "cargo is only a generic metal word")]
    assert [g["reported"] for g in result["regulon_operons"][0]["genes"]] == [True, True, True, False]
    assert result["summary"] == "Uptake: sbp, atp, perm"


def test_local_cargo_that_differs_from_the_call_is_reported_openly():
    tf = _gene(5000, "tf", "transcriptional regulator")
    copA = _gene(5100, "copA", "copper-translocating P-type ATPase")
    result = _run([tf, copA], tf, call="Cd(II)")
    assert result["program"] == "resistance" and result["basis"] == "local"
    assert result["local_targets"][0]["cargo_relation"] == "differs"
    assert result["cargo_check"] == "differs"
    assert result["cargo_differs"] == [{"gene": "copA", "cargo": ["copper"], "function": "efflux"}]


def test_regulon_record_must_rebuild_exactly():
    tf = _gene(5000, "tf", "transcriptional regulator")
    copA = _gene(9000, "copA", "copper-translocating P-type ATPase")
    wrong_members = _run([tf, copA], tf, [_operon("copA", ["copA", "copB"], 8800)], call="Cu+")
    too_far = _run([tf, copA], tf, [_operon("copA", ["copA"], 7000)], call="Cu+")
    for result in (wrong_members, too_far):
        assert result["regulon_targets"] == [] and result["regulon_unresolved"] == 1


def test_reconstructed_regulon_is_a_route_of_its_own_under_the_same_rule():
    tf = _gene(5000, "tf", "transcriptional regulator")
    znuA = _gene(9000, "znuA", "zinc ABC transporter substrate-binding protein ZnuA")
    copA = _gene(12000, "copA", "copper-translocating P-type ATPase")
    rebuilt = [_operon("znuA", ["znuA"], 8800), _operon("copA", ["copA"], 11800)]
    result = _run([tf, znuA, copA], tf, regulon=(), reconstructed=rebuilt, call="Zn2+")
    # the gene naming the call is reported, the one naming another element is not, exactly as on the
    # proposed regulon; the two routes stay apart and the class is their union
    assert [t["gene"] for t in result["reconstructed_targets"]] == ["znuA"]
    assert [(e["gene"], e["reason"]) for e in result["reconstructed_excluded"]] == [
        ("copA", "cargo is another element")]
    assert result["regulon_targets"] == [] and result["regulon_program"] == "undetermined"
    assert result["reconstructed_program"] == "acquisition"
    assert result["program"] == "acquisition" and result["basis"] == "reconstructed"
    assert len(result["reconstructed_operons"]) == 2 and result["regulon_operons"] == []
    # a gene both lists name is counted once, and the basis records both routes
    both = _run([tf, znuA], tf, regulon=[_operon("znuA", ["znuA"], 8800)], reconstructed=rebuilt,
                call="Zn2+")
    assert both["basis"] == "regulon+reconstructed"
    assert [f["genes"] for f in both["functions"]] == [["znuA"]]
    # no second list supplied: the route is empty and nothing else moves
    alone = _run([tf, znuA], tf, regulon=[_operon("znuA", ["znuA"], 8800)], call="Zn2+")
    assert alone["basis"] == "regulon" and alone["reconstructed_operons"] == []
    assert alone["program"] == "acquisition"


def test_divergent_operon_is_read_and_the_tf_gene_is_never_a_target():
    tf = _gene(5000, "zntR", "Zn(2+)-responsive transcriptional regulator")
    zntA = _gene(4800, "zntA", "Zn(II)/Cd(II)/Pb(II) translocating P-type ATPase ZntA", strand="-")
    result = _run([tf, zntA], tf, [_operon("zntR", ["zntR"], 4950)])
    assert result["program"] == "resistance" and result["basis"] == "local"
    assert [(t["gene"], t["context"]) for t in result["local_targets"]] == [("zntA", "divergent")]
    assert result["regulon_targets"] == []
    assert result["cargo_check"] == "agrees"


def test_siderophore_export_counts_as_acquisition():
    tf = _gene(5000, "fur", "ferric iron uptake transcriptional regulator")
    iroC = _gene(5100, "iroC", "salmochelin/enterobactin export ABC transporter IroC")
    result = _run([tf, iroC], tf, call="Fe2+")
    assert result["program"] == "acquisition"
    assert result["local_targets"][0]["direction"] == "out"
    assert result["functions"][0]["function"] == "siderophore"


def test_non_metal_calls_list_genes_but_have_no_program():
    tf = _gene(5000, "tf", "transcriptional regulator")
    zntA = _gene(5100, "zntA", "Zn(II)/Cd(II)/Pb(II) translocating P-type ATPase ZntA")
    result = _run([tf, zntA], tf, [_operon("zntA", ["zntA"], 4900)], call="formaldehyde")
    assert result["status"] == "not_applicable" and result["program"] == "not_applicable"
    assert result["local_targets"] == [] and result["regulon_targets"] == []
    assert result["local_genes"] == [{"gene": "zntA", "locus_tag": "locus_zntA", "context": "cotranscribed",
                                      "product": "Zn(II)/Cd(II)/Pb(II) translocating P-type ATPase ZntA"}]
    assert result["regulon_operons"][0]["genes"][0] == {
        "gene": "zntA", "locus_tag": "locus_zntA", "product": "Zn(II)/Cd(II)/Pb(II) translocating P-type ATPase ZntA"}


def test_reaction_direction_resolves_an_unresolved_transporter_and_conflict_vetoes():
    unknown = _gene(1200, "unknown", "copper transporter")
    regulon = [_operon("unknown", ["unknown"], 1100)]
    equation = "Cu(+)(in) + ATP = Cu(+)(out) + ADP"
    plain = _run([unknown], regulon=regulon, entries=[_annotation(unknown, equation)], call="Cu+")
    assert plain["program"] == "undetermined"
    resolved = _run([unknown], regulon=regulon, entries=[_annotation(unknown, equation, "left-to-right")],
                    call="Cu+")
    assert resolved["program"] == "resistance"
    assert resolved["regulon_targets"][0]["evidence"] == "product_annotation+physiological_reaction"
    assert resolved["regulon_targets"][0]["function"] == "efflux"
    exporter = _gene(1200, "exporter", "copper exporter")
    conflict = _run([exporter], regulon=[_operon("exporter", ["exporter"], 1100)],
                    entries=[_annotation(exporter, "Cu(+)(out) = Cu(+)(in)", "left-to-right")], call="Cu+")
    assert conflict["program"] == "undetermined"
    assert "direction conflict" in conflict["regulon_targets"][0]["evidence_note"]


def test_inputs_are_not_modified():
    tf = _gene(5000, "tf", "transcriptional regulator")
    zntA = _gene(5100, "zntA", "Zn(II)/Cd(II)/Pb(II) translocating P-type ATPase ZntA")
    regulon = [_operon("zntA", ["zntA"], 4900)]
    inducers = {"top": "Zn2+", "chemistry_snapshot": {"annotations": []}}
    before = deepcopy((regulon, inducers))
    ctx = GenomeContext("SYN", "N" * 16000, [tf, zntA])
    annotate_target_homeostasis(ctx, tf_locus=(tf.start, tf.end, tf.strand), regulon=regulon, inducers=inducers)
    assert (regulon, inducers) == before


def test_missing_context_is_undetermined_not_an_error():
    result = annotate_target_homeostasis(None, tf_locus=None, regulon=None, inducers={"top": "Zn2+"})
    assert result["program"] == "undetermined" and result["basis"] is None
    assert result["regulon_targets"] == result["local_targets"] == []
