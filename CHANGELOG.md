# Changelog

All notable public releases of RIIO (`tf-operator-predictor`) are recorded here.

## 1.0.0 — 2026-12-09

Initial public release of **RIIO** (Regulator, Inducer/Effector & Operator inference).

- **Family classification & genome discovery**:
  - Pfam-based transcription-factor family classification across 22 bacterial regulator families (`pyhmmer`) with
    homology-backed family confirmation, genome scanning (`tfop scan`), and BITACORA discovery integration.
  - Advisory `length_outlier` diagnostics for atypical candidate lengths.
- **Effector & redox inference**:
  - Multi-source effector consensus combining curated sequence-similarity network (SSN) clusters across 12
    metal-responsive regulator families, metal-coordination sequence gates, MetalNet2 structural site predictions,
    genomic neighborhood and operon chemistry, and published Ligify biosensor records.
  - Subgroup-aware unresolved metal reporting (`monovalent metal`, `metalloid`, `metal oxyanion`, `divalent metal`,
    or `metal`) and ArsR/SmtB SqrR-type persulfide/RSS redox sequence gate.
  - IUPAC oxidation-state ion formatting (`Zn(II)`, `Fe(II)`, `Cu(I)`, `As(III)`, `Cd(II)`, `MoO4(2-)`, etc.)
    across CLI, HTML reports, and GUI, with full AlphaFold 3 Server ion compatibility.
- **Operator discovery, regulon reconstruction & target homeostasis**:
  - Conservation-first phylogenetic footprinting and palindrome-guided operator motif discovery with multi-source
    logos (`tf_only`, `homolog`, `gathered`), per-hit promoter positioning, operator confidence tiers, and
    non-overlapping secondary candidate selection.
  - Genome-wide regulon reconstruction and 3-route post-prediction metal target-homeostasis annotation (local
    operon, proposed regulon, and gathered-motif rebuilt regulon) with shortlist-aware cargo matching.
  - Optional AlphaFold 3 complex jobset export (`.json`) and self-contained per-regulator HTML bundles
    (`REPORT.html`, `dossier.json`, `bundle_manifest.json`).
- **Packaged knowledge database & interfaces**:
  - Ships `predictor/data/riio_kb.sqlite` (with primary literature PMID/DOI citations and evidence tiers) and
    bundled family/SSN reference data verified by `predictor/data/MANIFEST.json`.
  - Cross-platform CLI (`tfop`) and interactive Streamlit web UI (`tfop-gui`) verified on Windows and Linux/WSL2.
