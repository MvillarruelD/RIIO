"""What metal-sensing regulators regulate: the functions of their target genes.

After operator ranking and effector calling, this module reads the genes a regulator is linked to and says
what each one does with the metal. Each gene is classified by an ordered, auditable rule table over its
product name and gene symbol. Every rule names one transporter, enzyme or protein family, never a benchmark
gene, and records three levels of detail:

* **class**, the regulator-level summary: ``acquisition`` (getting the metal in), ``resistance`` (getting
  rid of it, making it harmless or locking it away), ``other`` (building it into cofactors), or
  ``undetermined`` (a metal transporter whose direction cannot be read from its family);
* **function**, one of twelve categories under those classes (uptake, TonB energy coupling, siderophore
  synthesis and processing, heme degradation and iron release; efflux, enzymatic detoxification,
  metallochaperones, sequestration, storage, resistance protein of unstated mechanism; cofactor assembly;
  transport of unresolved direction);
* **family**, the named system (P1B-type ATPase, CDF, RND, ArsB/ACR3, NRAMP, ZIP, ABC importer, MerA
  mercuric reductase, CueO multicopper oxidase, ...), with the enzyme type for detoxification enzymes.

Transport direction (``in``/``out``) is per-gene evidence, not the label. Siderophore exporters serve
acquisition; the Mer transport proteins import Hg(II) for reduction, which serves detoxification.

Three routes are kept apart:

* ``local``: the divergent operon and the regulator's own cotranscribed run (genomic context). Every
  metal-handling gene is reported, with its cargo compared to the effector call. A cargo that differs
  from the call is shown, not hidden: it can mean a wrong call, a different co-regulated metal, or
  crosstalk between systems.
* ``regulon``: the operons of the regulator's proposed regulon (the predictor's ``regulon`` record: up to
  25 operons ranked by site q-value, no q cut-off). A gene from this route is reported only when the
  effector call names an element **and** the gene's product names that same element as its cargo, or the
  gene shares its operon with such a gene and its own cargo is generic or unstated (the ATPase and permease
  of an importer whose binding protein names the element). Other distant metal genes (cargo another
  element; generic or unstated cargo in an operon with no gene naming the element), and every distant
  gene of a class-level call (``divalent metal``, or no ion call), are recorded in ``regulon_excluded``
  and are not reported as targets. On the canonical runs a same-element gene sits in the proposed regulon
  of 12 of 42 element calls but of 5.7 % of non-metal regulators given the same calls; allowing generic
  cargo raised that chance rate to 15.5 %, and for class-level calls the chance rate (45 % and 53 %) matched
  the observed rate (8 of 20 and 3 of 4), so those links carry no information (analysis/transport_roles,
  EXP100).
* ``reconstructed``: the same rule over a second regulon list, rebuilt from the TF's gathered motif
  instead of from the winning operator counts, when supplied (``reconstructed=``). Live metal-class
  predictions supply this list automatically from ``multi_source_logos["gathered"]`` so live and replayed
  reports match (EXP101). The two lists differ because the motif differs, not the code: both come from
  ``signals.regulon.reconstruct_regulon``. On the canonical runs it passes the same chance test
  (a same-element gene in 6.4 % of non-metal regulons against 14 of 42 element calls, EXP101).

The class is the union over the routes in play, with its basis recorded. Activation versus repression is not
inferred. Every gene of both routes is also listed with its product (``local_genes``,
``regulon_operons``), so a reader can see what the regulator is linked to beyond the metal genes.

Background for the table: metal limitation activates import and mobilisation, metal excess induces efflux and
storage (Chandrangsu, Rensing & Helmann 2017, doi:10.1038/nrmicro.2017.15; Ma, Jacobsen & Giedroc 2009,
doi:10.1021/cr900077w); ABC systems that use a substrate-binding protein are importers (Davidson et al.
2008, doi:10.1128/MMBR.00031-07); transporter families as in TCDB (Saier et al.).
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import re

from predictor.annotate.context import find_tf_gene
from predictor.effector.chemical_identity import class_from_record, identity_key, transport_name
from predictor.effector.inducer_vocab import inducer_class_of
from predictor.effector.ligand import reactions_from_entry
from predictor.effector.operon_chemistry import (
    _gene_replicon,
    cotranscribed_run,
    divergent_partner,
    operon_from_partner,
)
from predictor.effector.substrate_map import is_regulator
from predictor.signals.regulon import DEFAULT_OPERON_MAX_GAP, operon_of


SCHEMA_VERSION = 4
RULES_VERSION = "2026-12-05c"
REGULON_PROMOTER_DISTANCE = 400      # the regulon's own site-to-first-gene window (signals.regulon)
SIDES = ("acquisition", "resistance")
CLASSES = ("acquisition", "resistance", "other", "undetermined")
PROGRAMS = ("acquisition", "resistance", "both", "other", "undetermined", "not_applicable")
ROUTES = ("regulon", "reconstructed", "local")

# function key -> (label, class). The order is the display order.
FUNCTIONS: dict[str, tuple[str, str]] = {
    "uptake": ("Uptake", "acquisition"),
    "energy_coupling": ("TonB energy coupling", "acquisition"),
    "siderophore": ("Siderophore synthesis, export and processing", "acquisition"),
    "iron_release": ("Heme degradation and iron release", "acquisition"),
    "efflux": ("Efflux", "resistance"),
    "detoxification": ("Enzymatic detoxification", "resistance"),
    "chaperone": ("Metallochaperone", "resistance"),
    "sequestration": ("Sequestration", "resistance"),
    "storage": ("Storage", "resistance"),
    "resistance_unspecified": ("Resistance protein, mechanism not stated", "resistance"),
    "cofactor": ("Metal cofactor assembly", "other"),
    "transport_unresolved": ("Transport, direction unresolved", "undetermined"),
}

# --------------------------------------------------------------------------- cargo vocabulary
# Element words and symbols -> one cargo label. Selenium is not a metalloid here; tellurium is.
_CARGO_WORDS = (
    ("zinc", r"zinc"), ("copper", r"copper|cupr\w*"), ("silver", r"silver"),
    ("gold", r"gold"), ("iron", r"iron|ferric|ferrous|ferri\w*|siderophore|enterobactin|salmochelin|"
                            r"mycobactin|vibriobactin|vulnibactin|yersiniabactin|aerobactin|hydroxamate|"
                            r"ferrichrome|ferrioxamine|coprogen|rhodotorulic|catecholate|exochelin|"
                            r"hem(?:e|in)|haem|hemoglobin|transferrin|lactoferrin"),
    ("manganese", r"manganese"), ("nickel", r"nickel"), ("cobalt", r"cobalt"), ("cadmium", r"cadmium"),
    ("lead", r"lead"), ("mercury", r"mercur\w*|alkylmercury|organomercurial"),
    ("arsenic", r"arsen\w*|organoarsenical"), ("antimony", r"antimon\w*"),
    ("molybdenum", r"molybd\w*"), ("tungsten", r"tungst\w*"), ("chromium", r"chromate|chromium"),
    ("tellurium", r"tellur\w*"), ("magnesium", r"magnesium"),
)
_CARGO_WORD_RE = [(label, re.compile(rf"\b(?:{pattern})\b", re.I)) for label, pattern in _CARGO_WORDS]
_SYMBOLS = {
    "Zn": "zinc", "Cu": "copper", "Ag": "silver", "Au": "gold", "Fe": "iron", "Mn": "manganese",
    "Ni": "nickel", "Co": "cobalt", "Cd": "cadmium", "Pb": "lead", "Hg": "mercury", "As": "arsenic",
    "Sb": "antimony", "Mo": "molybdenum", "W": "tungsten", "Cr": "chromium", "Te": "tellurium",
    "Mg": "magnesium",
}
_SYMBOL_ALT = "|".join(sorted(_SYMBOLS, key=len, reverse=True))
# In a product a symbol counts with a charge or oxidation state (Zn(2+), Cu(+), Ni(II), Fe2+, Co(2(+))) or
# inside a slash list of symbols (Ni/Co, Zn/Mn family).
_SYMBOL_RE = re.compile(rf"(?<![A-Za-z])({_SYMBOL_ALT})(?=\s?\(|\d\+|\+)")
_SLASH_SYMBOL_RE = re.compile(rf"(?<![A-Za-z/])((?:{_SYMBOL_ALT})(?:/(?:{_SYMBOL_ALT}))+)(?![A-Za-z/])")
_CALL_SYMBOL_RE = re.compile(rf"(?<![A-Za-z])({_SYMBOL_ALT})(?![a-z])")
_GENERIC_METAL_RE = re.compile(r"\b(?:heavy[- ]?metal|metal)\b", re.I)
_HEAVY = frozenset(_SYMBOLS.values()) - {"magnesium"}
# Cargo compatible with class-level metal/metalloid calls.
DIVALENT = frozenset({"manganese", "iron", "cobalt", "nickel", "copper", "zinc", "cadmium", "mercury", "lead"})
MONOVALENT = frozenset({"copper", "silver", "gold"})
METALLOID = frozenset({"arsenic", "antimony", "tellurium"})
OXYANION = frozenset({"molybdenum", "tungsten", "chromium"})


def cargo_of(text: str) -> tuple[str, ...]:
    """Metal and metalloid cargo named in a product; ``metal`` when only a generic word is present."""
    text = text or ""
    found = {label for label, pattern in _CARGO_WORD_RE if pattern.search(text)}
    found |= {_SYMBOLS[m.group(1)] for m in _SYMBOL_RE.finditer(text)}
    for m in _SLASH_SYMBOL_RE.finditer(text):
        found |= {_SYMBOLS[symbol] for symbol in m.group(1).split("/")}
    if not found and _GENERIC_METAL_RE.search(text):
        found.add("metal")
    return tuple(sorted(found))


def effector_elements(call: str | None) -> tuple[str, ...]:
    """Elements named by an effector call (``Zn2+`` -> zinc). Empty for class-level calls."""
    if not call:
        return ()
    text = str(call)
    found = {_SYMBOLS[m.group(1)] for m in _CALL_SYMBOL_RE.finditer(text)}
    found |= {label for label, pattern in _CARGO_WORD_RE if pattern.search(text)}
    return tuple(sorted(found))


def shortlist_elements(candidates=()) -> tuple[str, ...]:
    """Metal/metalloid elements named by an unresolved candidate shortlist."""
    found: set[str] = set()
    for item in candidates or ():
        if inducer_class_of(item) == "metal":
            found.update(effector_elements(item))
    return tuple(sorted(found))


def call_scope(call: str | None, candidates=()) -> tuple[str, frozenset]:
    """What a target's cargo is compared with: the called elements, a metal shortlist, or the called class.

    ``element``: the call names elements. ``shortlist``: class-level metal call backed by a compact
    element shortlist (e.g. Cu+/Au(I), As(III)/Sb(III)). ``monovalent``/``metalloid``/``oxyanion``/
    ``divalent``: class-level valence/group call. ``metal``: any metal or metalloid except magnesium."""
    elements = effector_elements(call)
    if elements:
        return "element", frozenset(elements)
    short = shortlist_elements(candidates)
    if 1 <= len(short) <= 3:
        return "shortlist", frozenset(short)
    low = str(call or "").lower()
    if "monovalent" in low:
        return "monovalent", MONOVALENT
    if "metalloid" in low:
        return "metalloid", METALLOID
    if "oxyanion" in low:
        return "oxyanion", OXYANION
    if "divalent" in low:
        return "divalent", DIVALENT
    return "metal", _HEAVY


def cargo_relation(cargo, scope: tuple[str, frozenset]) -> str:
    """``same_element`` / ``class_compatible`` / ``generic`` / ``differs`` / ``unstated``."""
    if not cargo:
        return "unstated"
    named = {c for c in cargo if c != "metal"}
    if not named:
        return "generic"
    mode, allowed = scope
    if named & allowed:
        return "same_element" if mode in ("element", "shortlist") else "class_compatible"
    return "differs"


RELATED = ("same_element", "class_compatible", "generic")   # local route: every relation is shown
REGULON_RELATED = ("same_element",)                           # regulon route: the called element only
OPERON_PARTNER = ("generic", "unstated")                      # ... and its operon's generic metal genes


# --------------------------------------------------------------------------- the rule table
@dataclass(frozen=True)
class Rule:
    key: str            # stable identifier recorded with every classified gene
    function: str       # a FUNCTIONS key, or "none" (vetoes the gene)
    direction: str | None  # in | out | None (not a transporter, or unresolved)
    family: str         # the named system, for the reader
    pattern: str        # regex over "product gene_symbol"
    cargo: str = "metal"  # metal: needs metal cargo in the product; heavy: a heavy metal; any: no check
    exclude: str = ""   # regex that vetoes the rule
    implied: str = ""   # cargo recorded when the product names none (CueO -> copper, ferritin -> iron)
    enzyme: str = ""    # reductase | oxidase | lyase | methyltransferase, for detoxification enzymes

    @property
    def program(self) -> str:
        return FUNCTIONS[self.function][1] if self.function in FUNCTIONS else "none"


_TRANSPORT_WORDS = (r"transport\w*|permease|channel|porin|pump|ATPase|carrier|symporter|antiporter|"
                    r"exporter|importer")
_SID = (r"siderophore|enterobactin|salmochelin|mycobactin|carboxymycobactin|vibriobactin|vulnibactin|"
        r"yersiniabactin|aerobactin|exochelin|ferrichrome|ferrioxamine|coprogen|rhodotorulic|catecholate|"
        r"hydroxamate|iron[- ]chelate|ferric citrate")
# Named siderophore biosynthesis clusters: enterobactin, mycobactin, vibriobactin, aerobactin,
# yersiniabactin, pyoverdine, pyochelin, and the catecholate precursor 2,3-dihydroxybenzoate.
_SID_SYNTH_SYMBOLS = (r"\bent[A-F]\b|\bybdZ\b|\bmbt[A-N]\b|\bvib[A-H]\b|\biuc[A-D]\b|\birp[1-5]\b|"
                      r"\bybt[A-Z]\b|\bpvd[A-Z]\b|\bpch[A-G]\b|2,3-dihydro-?2,3-dihydroxybenzoate|"
                      r"2,3-dihydroxybenzo")

# Order is load-bearing: the first matching rule wins. Metallophore and heme rules come before the
# export/import wording rules so that a siderophore exporter is acquisition, not efflux, and named
# efflux and uptake families come before the generic export/uptake wording so the family is recorded.
RULES: tuple[Rule, ...] = (
    # ---- acquisition: siderophores ----
    Rule("siderophore_export", "siderophore", "out", "siderophore exporter (EntS, IroC, VexGH)",
         rf"(?:{_SID}).*\bexport|\bexport\w*.*(?:{_SID})", "any", implied="iron"),
    Rule("siderophore_receptor", "uptake", "in", "TonB-dependent siderophore receptor",
         rf"(?:{_SID}).*(?:receptor|outer membrane transporter|porin)|"
         rf"(?:receptor|porin)\b.*(?:{_SID})|\bferrichrome porin", "any", implied="iron"),
    Rule("siderophore_abc", "uptake", "in", "siderophore / iron-chelate ABC importer (Fhu, Fep, Fec, Vct)",
         rf"(?:{_SID}).*\bABC\b|\bABC\b.*(?:{_SID})|siderophore[- ]binding protein", "any", implied="iron"),
    Rule("siderophore_transport", "siderophore", None,
         "siderophore transporter, direction not stated (export and import both serve acquisition)",
         rf"(?:{_SID}).*\btransport", "any", implied="iron"),
    Rule("siderophore_synthesis", "siderophore", None, "siderophore biosynthesis (Ent, Iro, Mbt, Vib, Iuc)",
         rf"(?:{_SID}).*(?:synth|thioesterase|carrier protein|glycosyltransferase|polyketide|isochorismat)|"
         rf"(?:synth\w*|biosynthesis|thioesterase)\b.*(?:{_SID})|{_SID_SYNTH_SYMBOLS}", "any",
         r"\bmen[A-H]\b|menaquinone|phylloquinone", implied="iron"),
    Rule("siderophore_processing", "siderophore", None,
         "siderophore processing (esterase, siderophore-iron reductase, ViuB)",
         rf"(?:{_SID}).*(?:esterase|reductase|interacting|utili[sz]ation)|"
         rf"(?:esterase|reductase|utili[sz]ation)\b.*(?:{_SID})|siderophore-interacting|chelate reductase",
         "any", implied="iron", enzyme="reductase or esterase"),
    # ---- acquisition: heme uptake and iron release ----
    Rule("heme_receptor", "uptake", "in", "TonB-dependent heme / hemoglobin / transferrin receptor",
         r"TonB-dependent\b.*\b(?:hem(?:e|in|oglobin)|transferrin|lactoferrin)", "any", implied="iron"),
    Rule("heme_abc_sbp", "uptake", "in", "heme ABC importer",
         r"\bhem(?:e|in)\b.*\bABC transporter\b.*\b(?:substrate|solute|periplasmic)[- ]binding", "any",
         implied="iron"),
    Rule("heme_abc_other", "transport_unresolved", None,
         "heme ABC component (an importer, or the Ccm/Cyd exporters)", r"\bhem(?:e|in)\b.*\bABC transporter",
         "any", r"\bcyd[CD]\b", implied="iron"),
    Rule("heme_degradation", "iron_release", None, "heme degradation (HutZ, HmuO, MhuD, ChuW)",
         r"\bheme utili[sz]ation|heme-degrading|heme oxygenase|heme (?:anaerobic )?degradation", "any",
         implied="iron"),
    Rule("bfd", "iron_release", None, "Bfd ferredoxin (iron release from bacterioferritin)",
         r"bacterioferritin-associated ferredoxin", "any", implied="iron"),
    # ---- acquisition: outer-membrane receptors and their energy supply ----
    Rule("tonb_receptor", "uptake", "in", "TonB-dependent receptor (cargo not stated)",
         r"TonB-dependent (?:outer membrane )?receptor|TonB-dependent receptor domain", "any",
         r"vitamin B12|cobalamin|colicin|\bbtuB\b"),
    Rule("tonb_system", "energy_coupling", None, "TonB-ExbB-ExbD energy transduction",
         r"\btonB\d?\b|\bexb[BD]\d?\b|Ton complex subunit|energy transducer TonB|ExbD/TolR family|"
         r"MotA/TolQ/ExbB proton channel", "any", r"TonB-dependent|TonB[- ]box"),
    # ---- not metal homeostasis despite metal words (cytochrome maturation, Fe-S enzymes, peptidases) ----
    Rule("not_homeostasis", "none", None, "metalloprotein, not a homeostasis system",
         r"\bccm[A-H]\b|cytochrome|\bcyd[CD]\b|heme lyase|heme exporter|heme O synthase|heme biosynth|"
         r"\bferrochelatase|ferredoxin|iron-sulfur (?:subunit|protein|binding|domain)|metallo-?hydrolase|"
         r"metallopeptidase|metalloprotease|metalloendopeptidase|metallophosphatase|metallophosphoesterase|"
         r"metallo-beta-lactamase|zinc finger|zinc ribbon|alcohol dehydrogenase|\bMBL\b|\bpeptidase\b|"
         r"\bprotease\b|dehydrogenase|oxidoreductase|\bZipA\b|cell division", "any",
         r"tellurite|arsen|\bArsJ\b|mercur|resistan|2,3-dihydroxybenzo|\bent[A-F]\b|\bmbt[A-N]\b"),
    # ---- resistance: named efflux families ----
    Rule("p1b_atpase", "efflux", "out", "P1B-type ATPase (CopA, ZntA, CadA, GolT, CtpC/V)",
         r"(?:translocating|transporting|exporting)\b.*\bATPase|\bP-type ATPase|\bCPx-type ATPase|\bP1B\b",
         "heavy", r"magnesium|\bK\(\+\)|potassium|\bheme\b|cation-(?:translocating|transporter)|metal cation"),
    # The mycobacterial Ctp ATPases are annotated "cation transporter ATPase <letter>" with no metal word,
    # so the rule above, which needs a heavy-metal cargo, cannot reach them. Every characterised member
    # exports: CtpB Cu(I), CtpC Zn and Mn, CtpD and CtpJ Co and Ni, CtpV Cu (Raimunda et al. 2014,
    # doi:10.1111/mmi.12428; Botella et al. 2011, doi:10.1016/j.chom.2011.08.006; Lopez et al. 2018,
    # doi:10.1016/j.bbamem.2017.10.019). The cargo stays generic, so a distant one is only ever an
    # operon partner, never an anchor.
    Rule("ctp_atpase", "efflux", "out", "P1B-type cation ATPase, cargo not stated (CtpA-CtpJ)",
         r"(?:metal )?cation[- ]transport(?:er|ing)?(?: P-type)? ATPase", "any", implied="metal"),
    Rule("cdf", "efflux", "out", "cation diffusion facilitator (ZitB, FieF, YiiP, CzcD, DmeF)",
         r"cation diffusion facilitator|\bCDF\b|\b(?:zitB|fieF|yiiP|czcD|dmeF)\b", "any", implied="metal"),
    Rule("hme_rnd", "efflux", "out", "RND heavy-metal efflux (CusCBA, CzcCBA, CnrCBA)",
         r"\bRND\b|resistance-nodulation|\bczc[ABC]\b|\bcus[ABC]\b|\bcnr[ABC]\b", "heavy"),
    Rule("rnd_multidrug", "efflux", "out", "RND efflux pump annotated multidrug (GesABC/MdsABC type)",
         r"multidrug efflux RND|multidrug efflux transporter outer membrane|\bmds[ABC]\b|\bges[ABC]\b", "any"),
    Rule("arsenical_transport", "efflux", "out", "arsenical exporter (ArsB, ACR3, ArsJ, ArsP; ArsA ATPase)",
         r"arsen\w*[- ]?transport|arsenite/antimonite|arsenical pump|organoarsenical eff?ux|arsenite efflux|"
         r"ACR3 family|\bacr3\b|\bars[ABJP]\b.*(?:transport|pump|membrane|permease|ATPase)", "any",
         r"reductase|methyltransferase"),
    Rule("mntp", "efflux", "out", "MntP manganese exporter", r"\bmntP\b|manganese efflux pump", "any",
         implied="manganese"),
    Rule("rcn", "efflux", "out", "RcnAB nickel/cobalt export", r"\brcn[AB]\b|nickel/cobalt efflux", "any",
         implied="metal"),
    Rule("fet", "efflux", "out", "FetAB iron exporter", r"\bfet[AB]\b|iron efflux ABC", "any", implied="iron"),
    Rule("explicit_efflux", "efflux", "out", "metal exporter (family not stated)",
         r"\b(?:export(?:er|ers|ing|s)?|efflux|effux|extrusion)\b"),
    Rule("metal_antiporter", "efflux", "out", "metal:H+ antiporter", r"antiporter"),
    # ---- resistance: Hg(II) import for reduction ----
    Rule("mer_transport", "detoxification", "in", "MerT/MerP/MerC Hg(II) uptake for reduction",
         r"\bmer[TPCEF]\b|mercur\w*[- ](?:ion )?transport", "any"),
    # ---- acquisition: named importer families, then explicit uptake wording ----
    Rule("abc_importer", "uptake", "in", "ABC importer with substrate-binding protein (Znu, Sit, Mnt, Nik, Mod)",
         r"\bABC(?:-type)? transporter\b"),
    Rule("ecf_importer", "uptake", "in", "energy-coupling factor importer (CbiMNQO)",
         r"\bECF transporter\b|energy-coupling factor"),
    Rule("feo", "uptake", "in", "ferrous iron uptake (FeoABC, EfeUOB)",
         r"\bfeo[ABC]\b|\befe[UOB]\b|ferrous iron transport|Fe\(2\(?\+\)?\)? transport"),
    Rule("nramp", "uptake", "in", "NRAMP divalent metal transporter (MntH)",
         r"\bnramp\b|\bmntH\b|natural resistance-associated", "any", implied="metal"),
    Rule("zip", "uptake", "in", "ZIP zinc/iron permease (ZupT)", r"\bzupT\b|\bZIP family\b", "any"),
    Rule("nicot", "uptake", "in", "NiCoT nickel/cobalt permease (HoxN, NixA, NicT)",
         r"\bhoxN\b|\bHupN\b|\bnixA\b|\bNicT\b|\bNiCoT\b|nickel[- ]transport integral membrane", "any"),
    Rule("cora_mgte", "uptake", "in", "CorA / MgtE magnesium-cobalt channel", r"\bcorA\b|\bmgtE\b", "any"),
    Rule("mg_p_type", "uptake", "in", "MgtA/MgtB Mg(2+)-importing P-type ATPase",
         r"magnesium[- ]translocating P-type ATPase|Mg2?\+? transport P-type ATPase", "any"),
    Rule("metal_symporter", "uptake", "in", "metal:H+ symporter (MntH, ZntB, PitA)", r"symporter"),
    Rule("high_affinity", "uptake", "in", "high-affinity metal transporter",
         rf"high-affinity\b.*(?:{_TRANSPORT_WORDS})"),
    Rule("zinc_periplasmic", "uptake", None, "periplasmic zinc-binding protein feeding ZnuABC (ZinT, ZrgA)",
         r"\bzinT\b|\bzrgA\b|metal-binding protein ZinT", "any", implied="zinc"),
    Rule("explicit_uptake", "uptake", "in", "metal importer (family not stated)",
         r"\b(?:uptake|import(?:er|ers|ing|s)?|influx)\b"),
    # ---- resistance: detoxification enzymes ----
    Rule("arsenate_reductase", "detoxification", None, "ArsC arsenate reductase",
         r"arsenate reductase|arsenate-mycothiol", "any", enzyme="reductase"),
    Rule("arsenite_methyltransferase", "detoxification", None, "ArsM arsenite methyltransferase",
         r"arsenite methyltransferase|\barsM\b", "any", enzyme="methyltransferase"),
    Rule("arsh", "detoxification", None, "ArsH organoarsenical oxidase", r"\barsH\b", "any",
         implied="arsenic", enzyme="oxidase"),
    Rule("arsi", "detoxification", None, "ArsI/CadI C-As lyase", r"ArsI/CadI|C-As lyase", "any",
         implied="arsenic", enzyme="lyase"),
    Rule("arsenic_resistance", "detoxification", None, "arsenic resistance protein", r"arsenic resistance",
         "any"),
    # The ArsJ route: this GAPDH makes 1-arseno-3-phosphoglycerate, which ArsJ then exports, so the pair
    # confers arsenate resistance (Chen et al. 2016, doi:10.1073/pnas.1607180113).
    Rule("arsj_gapdh", "detoxification", None, "ArsJ-associated GAPDH (1-arseno-3-phosphoglycerate route)",
         r"ArsJ-associated glyceraldehyde", "any", implied="arsenic", enzyme="dehydrogenase"),
    Rule("mercuric_reductase", "detoxification", None, "MerA mercuric reductase",
         r"mercuric reductase|\bmerA\b", "any", implied="mercury", enzyme="reductase"),
    Rule("organomercurial_lyase", "detoxification", None, "MerB organomercurial lyase",
         r"alkylmercury lyase|organomercurial lyase|\bmerB\b", "any", implied="mercury", enzyme="lyase"),
    Rule("copper_oxidase", "detoxification", None, "CueO multicopper oxidase",
         r"multicopper oxidase CueO|cuprous oxidase|\bcueO\b", "any", implied="copper", enzyme="oxidase"),
    Rule("tellurite_resistance", "detoxification", None, "tellurite resistance (TehB, TerB)",
         r"tellurite (?:resistance|methyltransferase)|\btehB\b|\bterB\b", "any", implied="tellurium"),
    # ---- other: metal cofactor assembly (before the chaperone rule, which would take HypA) ----
    Rule("moco_biosynthesis", "cofactor", None, "molybdenum cofactor biosynthesis (Moa, Mob, Moe, Mog)",
         r"molybdenum cofactor (?:biosynthesis|guanylyltransferase|cytidylyltransferase|insertion|sulfur)|"
         r"molybdopterin (?:synthase|biosynthesis|molybdo\w*transferase|adenylyltransferase)|"
         r"molybdopterin-(?:synthase|guanine)|\bmo[abeg][A-Z]\b", "any",
         r"oxidoreductase|reductase|dehydrogenase|mobili[sz]ation|relaxase|plasmid|\bMob[FL]\b",
         implied="molybdenum"),
    Rule("nickel_maturation", "cofactor", None, "Ni-enzyme maturation (HypA, HypB, UreEFG)",
         r"nickel (?:incorporation|metallochaperone)|Ni\(2\(\+\)\) incorporation|\bhyp[AB]\b|"
         r"urease accessory|\bure[DEFG]\b", "any", implied="nickel"),
    Rule("cobalt_insertion", "cofactor", None, "cobalt chelatase (CbiK, CbiX, CobN)",
         r"cobaltochelatase|\bcbi[KX]\b|\bcobN\b", "any", implied="cobalt"),
    Rule("fes_assembly", "cofactor", None, "Fe-S cluster assembly (Suf, Isc, ErpA, NfuA, CyaY)",
         r"iron-sulfur cluster (?:assembly|insertion|carrier|repair)|\bsuf[ABCDES]\b|\bisc[AU]\b|\berpA\b|"
         r"\bnfuA\b|\bcyaY\b|iron donor protein", "any", implied="iron"),
    # ---- resistance: chaperones, sequestration, storage ----
    Rule("metallochaperone", "chaperone", None,
         "metallochaperone of efflux / periplasmic binding (CopZ, CueP, GolB, CusF, ZraP)",
         r"\bcopZ\b|soluble Cu\(\+\) chaperone|copper chaperone|\bcueP\b|\bgolB\b|\bzraP\b|\bcusF\b|"
         r"periplasmic metallochaperone|metallochaperone|heavy[- ]metal[- ]associated", "any",
         r"hydrogenase|urease|\bhyp[AB]\b|\bure[EFG]\b", implied="metal"),
    Rule("metallothionein", "sequestration", None, "metallothionein (SmtA, MymT)",
         r"metallothionein", "any", implied="metal"),
    Rule("ftnb", "storage", None, "FtnB ferritin-like protein", r"\bftnB\b", "any", implied="iron"),
    Rule("iron_storage", "storage", None, "iron storage (ferritin, bacterioferritin, Dps)",
         r"\b(?:bacterio)?ferritin\b|\bbfr[AB]?\b|\bftn[A]?\b|\bDps\b|DNA starvation/stationary phase protection",
         "any", r"ferritin-like|ferredoxin", implied="iron"),
    Rule("metal_resistance", "resistance_unspecified", None, "metal resistance protein (mechanism not stated)",
         r"\bresist(?:ance|ant)\b"),
    # ---- metal transporter with unresolved direction ----
    Rule("transport_unresolved", "transport_unresolved", None,
         "metal transporter, direction not resolvable from its family", rf"\b(?:{_TRANSPORT_WORDS})\b"),
)

_COMPILED = tuple((rule, re.compile(rule.pattern, re.I),
                   re.compile(rule.exclude, re.I) if rule.exclude else None) for rule in RULES)
_REGULATOR_RE = re.compile(
    r"regulat(?:or|ory protein|ion protein)|repressor|activator|transcription(?:al)?\b|DNA-binding|"
    r"histidine kinase|response regulator|sigma factor|anti-sigma", re.I)
_HEAVY_WORD_RE = re.compile(r"heavy[- ]?metal", re.I)


def is_regulatory(product: str = "", name: str = "") -> bool:
    """A regulator, sensor kinase or sigma factor is never a target (EXP079 owner rule)."""
    return bool(_REGULATOR_RE.search(product or "")) or is_regulator(product or "", name or "")


def classify_gene(product: str, name: str = "") -> dict | None:
    """Classify one gene by the rule table; None when it is not a metal-homeostasis gene.

    Returns ``{rule, function, function_label, program, direction, family, enzyme, cargo}``; ``program`` is
    the class (acquisition, resistance, other, undetermined).
    """
    product = product or ""
    if not product or is_regulatory(product, name):
        return None
    text = f"{product} {name or ''}".strip()
    cargo = cargo_of(product)
    for rule, pattern, exclude in _COMPILED:
        if not pattern.search(text) or (exclude is not None and exclude.search(text)):
            continue
        if rule.cargo == "metal" and not cargo:
            continue
        if rule.cargo == "heavy" and not (set(cargo) & _HEAVY or _HEAVY_WORD_RE.search(product)):
            continue
        if rule.function == "none":
            return None
        if not cargo and rule.implied:
            cargo = (rule.implied,)
        return {"rule": rule.key, "function": rule.function, "function_label": FUNCTIONS[rule.function][0],
                "program": rule.program, "direction": rule.direction, "family": rule.family,
                "enzyme": rule.enzyme or None, "cargo": list(cargo)}
    return None


# --------------------------------------------------------------------------- reaction direction cue
def _reaction_cargo(raw: str) -> str | None:
    name = transport_name(raw)
    if not identity_key(name):
        return None
    cargo = cargo_of(name)
    return cargo[0] if len(cargo) == 1 and cargo[0] != "metal" else None


def reaction_direction(entries: list[dict]) -> tuple[str | None, str]:
    """Direction from UniProt/Rhea reactions with a recorded physiological direction.

    The same metal must sit on opposite compartments and the direction must be stated; an unordered
    equation is not a direction (Rhea convention). Returns (``in``/``out``/``conflict``/None, note).
    """
    found, notes = set(), []
    for entry in entries or ():
        for reaction in reactions_from_entry(entry):
            direction = reaction.physiological_direction
            if direction not in ("left-to-right", "right-to-left"):
                continue
            substrate = "right" if direction == "right-to-left" else "left"
            product = "left" if substrate == "right" else "right"
            sides = defaultdict(set)
            for item in reaction.occurrences:
                compartment = item.get("compartment")
                if compartment in ("in", "out") and (cargo := _reaction_cargo(item["name"])):
                    sides[cargo].add((item["side"], compartment))
            for cargo, seen in sides.items():
                uptake = {(substrate, "out"), (product, "in")} <= seen
                efflux = {(substrate, "in"), (product, "out")} <= seen
                if uptake != efflux:
                    found.add("in" if uptake else "out")
                    notes.append(f"{reaction.rhea or 'UniProtKB reaction'}: {cargo} {direction}")
    if len(found) > 1:
        return "conflict", "; ".join(notes)
    return (found.pop() if found else None), "; ".join(notes)


# --------------------------------------------------------------------------- targets and programs
def program_of(targets: list[dict]) -> str:
    sides = {t["program"] for t in targets} & set(SIDES)
    if len(sides) == 2:
        return "both"
    if sides:
        return sides.pop()
    return "other" if any(t["program"] == "other" for t in targets) else "undetermined"


def functions_of(targets: list[dict]) -> list[dict]:
    """The functions present, in display order, each with its genes and named families."""
    out = []
    for key, (label, klass) in FUNCTIONS.items():
        members = [t for t in targets if t["function"] == key]
        if members:
            out.append({"function": key, "label": label, "class": klass,
                        "genes": [t["gene"] for t in members],
                        "families": sorted({t["family"] for t in members})})
    return out


def _gene_symbol(gene) -> str:
    return gene.name or gene.locus_tag or gene.protein_id


def _classified(gene, entries: list[dict], scope) -> dict | None:
    hit = classify_gene(gene.product, gene.name)
    if hit is None:
        return None
    reaction, reaction_note = reaction_direction(entries)
    evidence, note = ["product_annotation"], hit["family"]
    if reaction:
        evidence.append("physiological_reaction")
        note = f"{note}; reaction: {reaction_note}"
        if reaction == "conflict" or (hit["direction"] and reaction != hit["direction"]):
            hit = {**hit, "program": "undetermined", "function": "transport_unresolved",
                   "function_label": FUNCTIONS["transport_unresolved"][0], "direction": None}
            note = f"{note}; direction conflict"
        elif hit["function"] == "transport_unresolved":
            function = "uptake" if reaction == "in" else "efflux"
            hit = {**hit, "program": FUNCTIONS[function][1], "function": function,
                   "function_label": FUNCTIONS[function][0], "direction": reaction}
    return {
        "gene": _gene_symbol(gene),
        "locus_tag": gene.locus_tag,
        "protein_id": gene.protein_id,
        "product": gene.product,
        "program": hit["program"],
        "function": hit["function"],
        "function_label": hit["function_label"],
        "family": hit["family"],
        "enzyme": hit["enzyme"],
        "direction": hit["direction"],
        "rule": hit["rule"],
        "cargo": hit["cargo"],
        "cargo_relation": cargo_relation(hit["cargo"], scope),
        "evidence": "+".join(evidence),
        "evidence_note": note,
    }


def effector_class_of(inducers: dict | None) -> str:
    """The stored sensor class (authoritative when present), else the class of the top call."""
    inducers = inducers or {}
    found, _ = class_from_record(inducers)
    return found or "undetermined"


def _resolve_regulon_operon(ctx, by_replicon, record) -> tuple[str, list] | None:
    """The operon a regulon record names, rebuilt from the gene model and checked member for member."""
    site = record.get("site") or ()
    first, strand, names = record.get("first_gene"), record.get("strand"), record.get("genes")
    if (len(site) != 2 or not all(isinstance(x, int) for x in site) or not first or not names
            or not 0 <= site[0] < site[1] <= len(ctx.sequence)):
        return None
    replicon = ctx.locate(site[0])[0]
    if ctx.locate(site[1] - 1)[0] != replicon:
        return None
    center = (site[0] + site[1]) // 2
    window = REGULON_PROMOTER_DISTANCE + (site[1] - site[0])
    genes = by_replicon.get(replicon, ())
    heads = [g for g in genes if _gene_symbol(g) == first and g.strand == strand
             and 0 <= ((g.start - center) if g.strand == "+" else (center - g.end)) <= window]
    if len(heads) != 1:
        return None
    members = operon_of(genes, heads[0], max_gap=DEFAULT_OPERON_MAX_GAP)
    if [_gene_symbol(g) for g in members] != list(names):
        return None
    return replicon, members


def _regulon_route(ctx, genes, by_replicon, annotations, records, *, scope, tf_key) -> dict:
    """One regulon list -> its reported targets, its excluded metal genes and every operon it lists.

    Both regulon routes (the prediction's own proposal and the reconstruction from the TF's gathered
    motif) are read by this one function, so they cannot drift apart.
    """
    targets, excluded, operons, seen = [], [], [], set()
    unresolved = 0
    records = [r for r in records or () if isinstance(r, dict) and r.get("first_gene")]
    for rank, record in enumerate(records, start=1):
        resolved = _resolve_regulon_operon(ctx, by_replicon, record) if genes else None
        if resolved is None:
            unresolved += 1
            continue
        replicon, members = resolved
        qvalue = record.get("qvalue")
        hits = [None if (gene.start, gene.end, gene.strand) == tf_key
                else _classified(gene, annotations[gene.protein_id], scope) for gene in members]
        # An operon is linked to the inducer when one of its genes names the called element; its metal genes
        # whose cargo is only generic or unstated (an importer's ATPase and permease) are the same system.
        anchored = any(hit and hit["cargo_relation"] in REGULON_RELATED for hit in hits)
        listed = []
        for gene, hit in zip(members, hits):
            key = (gene.start, gene.end, gene.strand)
            link = None
            if hit is not None and hit["cargo_relation"] in REGULON_RELATED:
                link = "names the called element"
            elif hit is not None and anchored and hit["cargo_relation"] in OPERON_PARTNER:
                link = "operon partner of a gene naming the called element"
            listed.append({"gene": _gene_symbol(gene), "locus_tag": gene.locus_tag, "product": gene.product,
                           "function": hit["function"] if hit else None, "reported": link is not None})
            if hit is None or (replicon, *key) in seen:
                continue
            seen.add((replicon, *key))
            hit.update(replicon=replicon, operon_head=members[0].locus_tag, regulon_rank=rank,
                       regulon_qvalue=qvalue, regulon_site=list(record["site"]))
            if link is not None:
                targets.append({**hit, "regulon_link": link})
            else:
                reason = {"differs": "cargo is another element", "generic": "cargo is only a generic metal word",
                          "unstated": "cargo not stated"}.get(hit["cargo_relation"], "class-level call")
                excluded.append({**{k: hit[k] for k in (
                    "gene", "locus_tag", "product", "function", "family", "cargo", "cargo_relation",
                    "regulon_rank", "regulon_qvalue")}, "reason": reason})
        operons.append({"rank": rank, "first_gene": record["first_gene"], "qvalue": qvalue,
                        "tier": record.get("tier"), "site": list(record["site"]), "genes": listed})
    return {"targets": targets, "excluded": excluded, "operons": operons, "unresolved": unresolved}


def collect_targets(ctx, *, tf_locus, regulon=None, reconstructed=None, chemistry_snapshot=None,
                    call: str | None = None, candidates=()) -> dict:
    """Classified genes on each route, with no applicability check (analysis controls use this)."""
    scope = call_scope(call, candidates=candidates)
    genes = sorted(ctx.genes, key=lambda gene: gene.start) if ctx is not None else []
    by_replicon, annotations = defaultdict(list), defaultdict(list)
    for gene in genes:
        if (replicon := _gene_replicon(ctx, gene)):
            by_replicon[replicon].append(gene)
    for annotation in (chemistry_snapshot or {}).get("annotations") or ():
        entry = annotation.get("entry") or (annotation.get("annotation") or {}).get("entry")
        if annotation.get("protein_id") and isinstance(entry, dict):
            annotations[annotation["protein_id"]].append(entry)

    tf_gene = find_tf_gene(ctx, *tf_locus[:2]) if genes and tf_locus and len(tf_locus) >= 2 else None
    tf_key = (tf_gene.start, tf_gene.end, tf_gene.strand) if tf_gene is not None else None

    # ---- the two regulon routes: each list's operons, metal genes whose cargo agrees with the call
    proposed = _regulon_route(ctx, genes, by_replicon, annotations, regulon, scope=scope, tf_key=tf_key)
    rebuilt = _regulon_route(ctx, genes, by_replicon, annotations, reconstructed, scope=scope, tf_key=tf_key)

    # ---- local route: divergent operon and the regulator's own cotranscribed run
    local_targets, local_genes = [], []
    if tf_gene is not None and (replicon := _gene_replicon(ctx, tf_gene)):
        partner = divergent_partner(genes, tf_gene, ctx=ctx)
        same_strand = cotranscribed_run(genes, tf_gene, ctx=ctx)
        unit = sorted([tf_gene, *same_strand], key=lambda gene: gene.start, reverse=tf_gene.strand == "-")
        routes = [("cotranscribed", unit[0], same_strand)]
        if partner is not None:
            routes.insert(0, ("divergent", partner, operon_from_partner(genes, partner, ctx=ctx)))
        local_seen = set()
        for context, head, members in routes:
            for gene in members:
                key = (gene.start, gene.end, gene.strand)
                if key == tf_key or key in local_seen:
                    continue
                local_seen.add(key)
                hit = _classified(gene, annotations[gene.protein_id], scope)
                local_genes.append({"gene": _gene_symbol(gene), "locus_tag": gene.locus_tag,
                                    "product": gene.product, "context": context,
                                    "function": hit["function"] if hit else None})
                if hit is not None:
                    hit.update(replicon=replicon, operon_head=head.locus_tag, context=context)
                    local_targets.append(hit)
    return {"regulon_targets": proposed["targets"], "local_targets": local_targets,
            "regulon_excluded": proposed["excluded"], "regulon_operons": proposed["operons"],
            "regulon_unresolved": proposed["unresolved"],
            "reconstructed_targets": rebuilt["targets"], "reconstructed_excluded": rebuilt["excluded"],
            "reconstructed_operons": rebuilt["operons"], "reconstructed_unresolved": rebuilt["unresolved"],
            "local_genes": local_genes}


def _cargo_check(targets: list[dict]) -> str:
    """Across reported genes with a named cargo: ``agrees``, ``differs``, ``mixed`` or ``not_checked``."""
    relations = [t["cargo_relation"] for t in targets if t["cargo_relation"] in
                 ("same_element", "class_compatible", "differs")]
    if not relations:
        return "not_checked"
    differs = sum(r == "differs" for r in relations)
    return "agrees" if not differs else "differs" if differs == len(relations) else "mixed"


def _summary(functions: list[dict]) -> str:
    return "; ".join(f"{f['label']}: {', '.join(f['genes'])}" for f in functions)


def annotate_target_homeostasis(ctx, *, tf_locus, regulon=None, reconstructed=None, inducers=None) -> dict:
    """The ``target_homeostasis`` record of one prediction (schema 4). Reads its inputs; writes nothing.

    ``reconstructed`` is an optional second regulon list in the same record format, built from the TF's
    gathered motif rather than from the winning operator counts. Live metal-class predictions supply it
    automatically from ``multi_source_logos["gathered"]``; callers may also pass ``None``.
    """
    inducers = inducers or {}
    effector_class = effector_class_of(inducers)
    call = inducers.get("top")
    candidates = tuple(inducers.get("candidates") or ())
    scope = call_scope(call, candidates=candidates)
    record = {
        "schema_version": SCHEMA_VERSION,
        "rules_version": RULES_VERSION,
        "status": "annotated",
        "effector_class": effector_class,
        "effector_call": call,
        "effector_elements": sorted(scope[1]) if scope[0] in ("element", "shortlist") else [],
        "cargo_scope": scope[0],
        "program": "not_applicable",
        "basis": None,
        "regulon_program": "not_applicable",
        "reconstructed_program": "not_applicable",
        "local_program": "not_applicable",
        "functions": [],
        "summary": "",
        "regulon_targets": [],
        "reconstructed_targets": [],
        "local_targets": [],
        "cargo_check": "not_checked",
        "cargo_differs": [],
        "regulon_excluded": [],
        "regulon_operons": [],
        "regulon_unresolved": 0,
        "reconstructed_excluded": [],
        "reconstructed_operons": [],
        "reconstructed_unresolved": 0,
        "local_genes": [],
        "policy": {"regulon": "operons of the proposed regulon (up to 25, ranked by site q-value, no q "
                              "cut-off); a gene is reported when the call names an element and the gene's "
                              "product names that element as its cargo, or it shares its operon with such a "
                              "gene and its own cargo is generic or unstated",
                   "reconstructed": "the same rule over the regulon rebuilt from the TF's gathered motif, "
                                    "when one is supplied; empty otherwise",
                   "local": "divergent operon and cotranscribed run; every metal-handling gene is reported, "
                            "with its cargo compared to the call",
                   "regulatory_mode": "not inferred (activation or repression)",
                   "scope": "metal and metalloid effector calls"},
    }
    if effector_class != "metal":
        # No target program; the linked genes are still listed with their products for the reader.
        found = collect_targets(ctx, tf_locus=tf_locus, regulon=regulon, reconstructed=reconstructed,
                                call=None)
        record["status"] = "not_applicable"
        for route in ("regulon", "reconstructed"):
            record[f"{route}_operons"] = [
                {**o, "genes": [{k: g[k] for k in ("gene", "locus_tag", "product")} for g in o["genes"]]}
                for o in found[f"{route}_operons"]]
            record[f"{route}_unresolved"] = found[f"{route}_unresolved"]
        record["local_genes"] = [{k: g[k] for k in ("gene", "locus_tag", "product", "context")}
                                 for g in found["local_genes"]]
        return record
    found = collect_targets(ctx, tf_locus=tf_locus, regulon=regulon, reconstructed=reconstructed,
                            chemistry_snapshot=inducers.get("chemistry_snapshot"), call=call,
                            candidates=candidates)
    record.update(found)
    record["regulon_program"] = program_of(found["regulon_targets"])
    record["reconstructed_program"] = program_of(found["reconstructed_targets"])
    record["local_program"] = program_of(found["local_targets"])
    merged, keys = [], set()
    for target in (found["local_targets"] + found["regulon_targets"]
                   + found["reconstructed_targets"]):
        key = (target["replicon"], target["locus_tag"], target["protein_id"])
        if key not in keys:
            keys.add(key)
            merged.append(target)
    record["program"] = program_of(merged)
    deciding = set(SIDES) if record["program"] in (*SIDES, "both") else {"other"}
    basis = [route for route in ROUTES if any(t["program"] in deciding for t in found[f"{route}_targets"])]
    record["basis"] = "+".join(basis) if basis else None
    record["functions"] = functions_of(merged)
    record["summary"] = _summary(record["functions"])
    record["cargo_check"] = _cargo_check(merged)
    record["cargo_differs"] = [{"gene": t["gene"], "cargo": t["cargo"], "function": t["function"]}
                               for t in merged if t["cargo_relation"] == "differs"]
    return record


def unavailable_record(reason: str) -> dict:
    """What the pipeline stores when the annotation itself fails; the prediction is unaffected."""
    return {"schema_version": SCHEMA_VERSION, "rules_version": RULES_VERSION, "status": "unavailable",
            "reason": reason, "program": "undetermined", "basis": None,
            "regulon_program": "undetermined", "reconstructed_program": "undetermined",
            "local_program": "undetermined", "functions": [], "summary": "",
            "regulon_targets": [], "reconstructed_targets": [], "local_targets": [],
            "cargo_check": "not_checked", "cargo_differs": [],
            "regulon_excluded": [], "regulon_operons": [], "regulon_unresolved": 0,
            "reconstructed_excluded": [], "reconstructed_operons": [], "reconstructed_unresolved": 0,
            "local_genes": []}
