# RIIO Technical Methods (`v1.0.0`)

This document provides the complete methodological specification for the **Regulator, Inducer, and Operator Inference (RIIO)** pipeline (`v1.0.0`, Python distribution `tf-operator-predictor`), its packaged knowledge database (`riio_kb.sqlite` release `1.0.0`, stage `6h`, canonical dump SHA-256 `cee4699bdde4b1a8e41c9db9e9a36edd1536cf674f34b0c16c3c3841e560d775`), its benchmark and null-model evaluation on *Escherichia coli* K-12 MG1655 and *Salmonella enterica* serovar Typhimurium SL1344, its four-genome pathogen survey, and the 60-regulator AlphaFold 3 / specificity-determining position (SDP) structural census reported in the accompanying study.

Every parameter reported below can also be printed live directly from the defining modules via `tfop params --markdown` (see `predictor/params.py`). For stage-by-stage bundle keys, external engines, metal-coordination motif prevalence measurements, and AlphaFold 3 job export details, see [DATA_FLOW.md](DATA_FLOW.md), [ENGINES.md](ENGINES.md), [METAL_SIGNATURES.md](METAL_SIGNATURES.md), and [AF3.md](AF3.md).

> **Provenance note:** All benchmark and four-genome survey analyses in the manuscript were generated with production commit `98a9158` (`RIIO_final_run_20261208`, structure prediction off, MetalNet2 enabled). All Python prediction modules (`predictor/`) and packaged reference data (`riio_kb.sqlite`, Pfam HMMs, SSN cluster FASTAs, and Ligify snapshot) in the public `RIIO v1.0.0` release are byte-for-byte identical to commit `98a9158`, differing only in the package version string in `predictor/__init__.py`. All computational outputs—effectors, operators, regulons, target homeostasis programs, and structural complexes—represent computational hypotheses for experimental prioritization rather than experimental validation.

---

## 1. Architecture, Entry Modes, and Non-Circularity Invariants

RIIO links candidate regulator discovery, family classification, effector inference, operator prediction, regulon reconstruction, and post-prediction target-homeostasis annotation within a single uniform workflow. It supports two entry modes:

1. **Genome-wide discovery mode** (`tfop genome` / `run_genome()`): accepts NCBI RefSeq/GenBank assembly accessions or local genome FASTA, GFF3, GenBank, or proteome files, screens the translated proteome with BITACORA v1.3 against SSN-cluster profiles, confirms family membership against signature Pfam HMMs, and passes each candidate into the per-TF prediction core.
2. **Targeted protein mode** (`tfop predict` / `tfop batch` / `predict()` / `predict_many()`): accepts single or batched protein sequences or accessions directly, bypassing genome discovery and proceeding straight into the identical per-TF prediction core.

All regulator families traverse the exact same inference path (`predictor/pipeline.py:run_novel`), with no family-specific operator discovery branches or hidden heuristics. Three strict non-circularity invariants are enforced throughout:

- **Effector-to-operator independence:** Effector inference never boosts, weights, or filters operator discovery or ranking.
- **Operator-to-effector independence:** Predicted operators and reconstructed regulons never feed back into effector classification or ion calling.
- **Read-only target homeostasis:** Post-prediction annotation of linked metal-handling genes (`target_homeostasis`) runs strictly after effector calling, operator ranking, and regulon reconstruction, modifying none of them.

---

## 2. Packaged Knowledge Database (`riio_kb.sqlite`) and Reference Assets

Runtime inference reads an immutable, checksum-verified reference tree (`predictor/data/MANIFEST.json`) shipped directly inside the package:

- **SQLite knowledge database (`riio_kb.sqlite`, release `1.0.0`, stage `6h`):** Encodes **71 SSN clusters** spanning all twelve single-component metalloregulator-containing families (35 metal, 18 non-metal, 12 redox, 2 multidrug, and 4 uncharacterized clusters) across **288,212 member sequences** (**285,672 distinct UniProt accessions**): ArsR/SmtB (10 clusters, 74,698 sequences), LysR-type/LTTR (3, 51,134), Fur (14, 38,027), MerR (10, 37,773), CsoR/FrmR (10, 24,803), MarR/SlyA (3, 18,830), Rrf2 (5, 10,240), DtxR/MntR (5, 9,323), GntR (5, 8,608), NikR (1, 7,575), CopY (4, 6,869), and TetR/AcrR (1, 332).
- **Experimental anchors and binders:** **175 expanded experimental cluster anchors** (168 shipped baseline plus 7 expanded anchors), **192 curated metal binders** (MerR 100, ArsR 48, Fur 22, CsoR 5, DtxR 5, NikR 3, MarR 2, Rrf2 2, TetR 2, CopY 1, GntR 1, LysR 1), and one manually curated ion gap-fill entry for *M. tuberculosis* KmtR (`O53838`, Ni(II); Campbell et al., 2007).
- **Literature operator sites and citations:** **15,945 literature operator binding sites** (15,696 active; 249 stored in the `salmonella_osman2019` holdout partition) aggregated from CollecTF (5,969), RegulonDB 14.5 (5,080), PRODORIC (3,160), DBTBS (1,385), GroovDB (333), and manual ArsR/MerR curation (18), backed by **3,892 bibliographic citations** (3,446 with PubMed IDs and 3,439 with DOIs).
- **Supporting packaged libraries:** **89 Pfam signature HMMs** (`refs/tf_pfam.hmm`) covering 22 bacterial TF families, **33 foreign-family competitor Pfam HMMs** (`refs/competitor_pfams.hmm`), **24 catalogued metal-coordination signatures** (`refs/metal_signatures.json`), **71 SSN cluster FASTAs** (`ssn/clusters/`), **12 family member search FASTAs** (`ssn/database/`), and a vendored snapshot of **3,164 published Ligify records** (`refs/ligify_db.json.gz`, retrieved 2026-09-02; d’Oelsnitz et al., 2024a).

Every curated database record carries an explicit evidence-ladder rank:
- **Operator sites (`S1–S5`):** `S1` (5,576; footprinting, DNA-bound experimental structures, purified binding with site mutation, or RegulonDB Strong/Confirmed classical binding), `S2` (1,883; purified protein–DNA binding or RegulonDB Weak classical binding), `S3` (1,915; high-throughput or expression assays), `S4` (6,063; indirect evidence), and `S5` (508; computational or unrecorded assays).
- **Effector claims (`I2–I5`; `n = 347` rows):** `I2` (238; primary-literature experimental or curated effector evidence), `I3` (13; omics evidence), and `I5` (96; unverified or computational labels).
- **Metal-binding claims (`B1–B4`; `n = 103` rows):** `B1` (6; metal-bound experimental PDB structures), `B3` (40; UniProtKB `BINDING` inferred by similarity), and `B4` (13; weaker curated binding records).

Benchmark reference truth sets restrict eligibility strictly to primary high-confidence evidence (`S1–S2`, `I1–I2`). Sequence-group self-exclusion prevents query leakage in optional literature-seeded candidate displays.

---

## 3. Candidate Discovery, Family Classification, and SSN Cluster Assignment

### 3.1. BITACORA v1.3 genome-wide discovery

For genome and proteome inputs, RIIO screens the translated proteome with **BITACORA v1.3** (Vizueta et al., 2020; pinned commit `715950426b70b029279343dcc541115dfee20352`) combining BLASTP (Camacho et al., 2009) and HMMER (Eddy, 2011) searches at `E ≤ 1 × 10⁻⁵` against **15 SSN-cluster seed profiles** representing metal-responsive clusters across all twelve families: `BsCzrA` (`ArsR_c2`, `PF01022`), `mtNmtR` (`ArsR_c7`, `PF01022`), `PbrR` (`MerR_2`, `PF00376`), `ecZntR` (`MerR_9`, `PF00376`), `ecFur` (`Fur_ecFur`, `PF01475`), `ecZur` (`Fur_ecZur`, `PF01475`), `CsoR_bsCsoR` (`CsoR_bsCsoR`, `PF02583`), `DtxR_bsMntR` (`DtxR_bsMntR`, `PF01325`), `Rrf2_ecIscR` (`Rrf2_ecIscR`, `PF02082`), `MarR_AdcR` (`MarR_c1`, `PF01047`), `GntR_LldR` (`GntR_c3`, `PF00392`), `TetR_SczA` (`TetR_c1_tetR`, `PF00440`), `CopY_saMecI` (`CopY_c4`, `PF03965`), `LysR_ModE` (`LysR_ModE`, `PF00126`), and `NikR_NikR` (`NikR_c1`, `PF08753`). Tracked patches (`predictor/_engines/bitacora_patches/*.pl`) relax upstream BITACORA HSP-coverage cutoffs (2/3 query, 0.80 subject) to **0.50 query or 0.50 subject**, and the runner carries forward **full-length protein sequences keyed by accession** while retaining BITACORA domain-trim coordinates solely as metadata.

### 3.2. Signature-domain family classification and competitor veto

Every candidate is classified by scanning full-length sequences with **PyHMMER** (Larralde & Zeller, 2023) against the packaged **89 signature Pfam HMMs** (22 bacterial TF families) and **33 competitor Pfam HMMs** (Finn et al., 2014; `predictor/annotate/family_rule.py`):

1. **Pfam gathering threshold (`pfam_ga`):** A family is called when one of its signature domains passes both sequence and domain Pfam gathering thresholds (`GA`). If multiple families pass, the highest bit score wins. During genome discovery, the discovery profile's family is retained over a higher-scoring foreign signature only within a **3.0-bit margin** (`DISCOVERY_PRIOR_MARGIN_BITS = 3.0`, an 8-fold likelihood ratio); larger margins reassign the candidate to its true signature family (e.g., cleanly separating *M. tuberculosis* HxlR [Rv1725c, Rv3095] and IclR-type [Rv1719] hits from the twelve studied families).
2. **Homology rescue (`homology`):** When no signature domain passes `GA`, a weak signature hit (`E ≤ 1 × 10⁻³`) is rescued if independent sequence identity to a curated TF reference or family SSN reaches **≥ 40%** (`homology_min_identity = 0.40`).
3. **Competitor veto (`competitor`):** If any foreign-family competitor domain passes its `GA` threshold with a higher bit score than the best signature domain (excluding explicitly compatible response-regulator receiver domains in LuxR/FixJ), the candidate is rejected.

### 3.3. SSN cluster assignment

Classified regulators belonging to one of the twelve SSN families are mapped to an SSN cluster (`predictor/annotate/homolog_selection.py`) by O(1) exact accession lookup in `riio_kb.sqlite`, or otherwise by **MMseqs2** search (Steinegger & Söding, 2017) against the family member database requiring a best-hit sequence identity **≥ 60%** (`MIN_IDENTITY = 0.60`) and **≥ 50% voting support** (`min_support = 0.50`) among aligned homologs.

---

## 4. Five-Channel Effector Inference and Gated Evidence Fusion

Effector inference (`predictor/effector/inducer.py`) evaluates five independent evidence channels, retains every channel's raw verdict and evidence payload in the output dossier, and fuses them under strict source precedence (**SSN cluster and coordination/redox signatures > published Ligify database > local operon chemistry**) in which individual channels may abstain:

1. **Curated SSN cluster & curated-binder transfer (`ssn_cluster`):** Transfers curated cluster effector labels from `riio_kb.sqlite` and checks direct global BLOSUM62 sequence alignment against curated metal binders in the same family (**≥ 50% identity** normalized by shorter sequence length). Metal cluster labels are gated against family coordination chemistry so non-metal members of metal-sensing families are not misassigned.
2. **Family-scoped metal-coordination and redox signatures (`coordination`; `predictor/structure/metal_site.py`):** Evaluated in strict precedence order:
   - *SoxR `[2Fe–2S]` motif:* `C-X₂-C-X-C-X₄₋₆-C` → `redox`.
   - *Rrf2 family:* `redox`, corroborated by the `[Fe–S]` ligation triad `C-X₄₋₆-C-X₄₋₆-C` (present in 74.0% of Rrf2 SSN members vs. ≤ 3.3% across all other families).
   - *Positive family metal-coordination gates (six families):* MerR C-terminal `C-X₇₋₈-C` starting beyond 55% of chain length; ArsR/SmtB α3 thiol `C-X₂₋₈-C` (`≥ 2` Cys) or α5 `D-X-H-X₁₀-H-X₂-[H/E]` (bare `H-X₂-H` pairs are logged for inspection only and never assert a site); NikR `H-X-H-X₄₋₇-C`; CsoR/FrmR `≥ 2` His and `≥ 1` Cys (separating metal-sensing CsoR/RcnR from formaldehyde-sensing FrmR); and Fur regulatory site-2 `HH[H/D]H` or site-1 `H-X₁₋₃-H` + `≥ 2` Cys.
   - *Negative metal-family gate & ArsR persulfide gate:* Within metal-sensing families, a negative coordination gate routes non-metal members to `organic`, except in ArsR/SmtB where the **SqrR/BigR persulfide-sensing cysteine-pair gate** (two cysteines separated by `65–67` residues, second cysteine at `≥ 85%` of chain length, `≤ 3` total cysteines; evaluated only when the ArsR metal gate is negative) routes matching proteins to `redox` (persulfide / reactive sulfur species). Validated across all 74,698 shipped ArsR/SmtB SSN members, this gate matches 7,068/12,361 (57.2%) of cluster `ArsR_c7` vs. 286/62,337 (0.46%) across all other nine ArsR clusters (**96.1% PPV**, **124-fold enrichment**, 5/5 curated RSS binders, 0/6 metal binders).
3. **Optional family-agnostic MetalNet2 (`metalnet`; `predictor/structure/metalnet.py`):** Runs MetalNet2 (Zhang et al., 2024; requiring MSA depth **≥ 16** sequences, else abstains). MetalNet2 contributes metal-site presence where family-specific gates are silent (DtxR/MntR, CopY, MarR/SlyA, GntR, LysR, TetR/AcrR) and never overturns a decisive family gate. Its predicted metal ion type is kept strictly as an advisory annotation and never names the headline ion. In **GntR**, a literature-based structural-site caveat preserves the organic effector class while transparently reporting the predicted C-terminal Zn(II) binding residues.
4. **Genomic neighborhood (`neighborhood`; `predictor/annotate/neighborhood.py`):** Scans **6 genes per flank** for annotated metal-handling genes within **500 bp** (`VERY_NEAR_BP = 200 bp`). Contributes weakest class-level metal support only when both family chemistry and MetalNet2 are silent, and never names an ion.
5. **Ligify lookup & operon reaction chemistry (`ligify_db` / `operon_chem`; `predictor/effector/ligify_db.py`, `operon_chemistry.py`):** Checks exact RefSeq accession or sequence hash in the vendored 3,164-record Ligify database, followed by near-identical organic-effector homologs (**≥ 99% identity**, **≥ 90% coverage**, empirical concordance weight **0.886**; metal/monatomic ligands excluded from homolog transfer). Independently, a promoter-gated operon walk identifies the divergent partner (intergenic gap **≤ 1,000 bp**) and the regulator's own co-transcribed run, walking co-directional genes with intergenic gaps **≤ 300 bp** up to an outer span of **8,000 bp** (stopping at non-coding RNAs and replicon boundaries). Enzymatic reactions mined from UniProtKB/Rhea/ChEBI are scored with the Ligify context ranking formula (`effector/rank.py`), excluding currency metabolites and macromolecules; tied reaction participants remain explicitly unresolved. Whenever direct metal-coordination or redox evidence is present, operon chemistry is down-weighted to **0.10** (**0.30** for silent-gate metalloregulator family priors) and suppressed below **0.50** (`LIGIFY_SUPPRESSED_WEIGHT = 0.50`).

Final effector headlines report one of four classes (**metal**, **redox/reactive species**, **organic**, or **undetermined**) and, when supported, a single metal species in IUPAC oxidation-state notation (e.g., `Zn(II)`, `Fe(II)`, `Cu(I)`, `As(III)`). When an assigned SSN cluster harbors multiple annotated metal effectors without a single-ion resolution, RIIO emits an explicit **chemical-subgroup shortlist** (`monovalent metal`, `metalloid`, `metal oxyanion`, `divalent metal`, or `metal`) rather than forcing an arbitrary single-ion assignment.

---

## 5. Conservation-First Operator Discovery, Regulon Reconstruction, and Target Homeostasis

### 5.1. Autoregulatory window and homologous promoter gathering

Independently of effector inference, RIIO locates the regulator gene in its genome (from GFF coordinates or BLAST+ resolution) and extracts a **400-bp autoregulatory discovery window** immediately flanking the regulator's intergenic boundary. For phylogenetic conservation scoring:

- **SSN-cluster promoters (primary route):** When the regulator maps to an SSN cluster, up to **25 representative cluster members** (`n_cluster_genomes = 25`) are mapped through UniProt and NCBI Identical Protein Groups (IPG) to up to **60 non-redundant genomic loci** (at most 2 loci per protein), extracting strand-oriented **−350 to +30 bp** promoter windows (`PROMOTER_UPSTREAM = 350`, `PROMOTER_DOWNSTREAM = 30`).
- **BLAST fallback:** If the family has no SSN or fewer than **4** SSN-cluster promoter regions are obtained (`MIN_SSN_PROMOTER_REGIONS = 4`), RIIO falls back to local BLAST-similarity homolog promoters (up to **12 regions**, `BLAST_HOMOLOG_REGIONS = 12`).
- **Optional MSA expansion:** When fewer than **8** local/SSN promoter regions are collected (`min_local = 8`), optional UniRef multiple sequence alignment expansion via ColabFold (Mirdita et al., 2022; requesting **≥ 20 mappable orthologues**, `MIN_MAPPABLE_ORTHOLOGS = 20`) deepens the promoter set.

### 5.2. De novo repeat discovery, seed selection, and genome-wide rescan

Within the 400-bp discovery window, inverted repeats (IRs) and direct repeats (DRs) are enumerated with a uniform family-agnostic geometry (**half-site 4–9 bp**, **spacer 0–21 bp**; `DEFAULT_PRIOR`). Low-complexity and period-2 dinucleotide-repeat half-sites are penalized (`[0.2, 1.0]`). Each candidate receives a raw repeat score `S_repeat = 2m − h` (for `m` matching bases in a half-site of length `h`) boosted by homolog conservation `C_homolog` via `S_final = S_repeat × (1 + C_homolog)`.

The top **8** candidates (`top_k = 8`) are clustered by motif width within **±3 bp** (`tol = 3`), and the largest-support width cluster (`cluster0`, selected strictly without access to family labels, effectors, or curated sites) constructs the seed position weight matrix (PWM; pseudocount **0.25** per base, flanking columns trimmed below **0.35 bits** information content, 3–40 hits retaining the top 75%). The seed PWM is scanned across all intergenic regions of the target genome on both DNA strands using exact score-distribution p-values (**`p ≤ 1 × 10⁻⁴`**). Candidate sites are ranked by:

```text
combined_score = -log10(p) + log10(prior)
```

using a tiered genomic-locality prior (`DEFAULT_PRIORS`): **tier 1** (`1.00`, intergenic region immediately flanking the regulator), **tier 2** (`0.60`, divergent intergenic promoters), and **tier 3** (`0.35`, all other intergenic regions; coding tier 4 = `0.10` is excluded under default `scope = "intergenic"`). The primary operator and top 5 ranked candidates are reported alongside autoregulation flags (within **80 bp** of the regulator's own operator window), multi-source sequence logos (`tf_only`, pre-MSA `homolog`, and genome-wide `gathered`), and relative σ⁷⁰ promoter-occlusion annotations computed with **PromoterCalculator v1.2.4** (LaFleur et al., 2022; canonical spacer **17 bp**, elongated spacer flag **≥ 18 bp**).

### 5.3. Regulon reconstruction and read-only target-homeostasis annotation

Significant intergenic operator hits (`p ≤ 1 × 10⁻⁴`) are assigned to the nearest downstream first genes transcribed away from the site within **400 bp** (looking up to 2 genes deep per side to avoid blockage by small convergent ORFs) and extended into co-directional operons using an intra-operon intergenic gap cutoff of **≤ 150 bp** (Salgado et al., 2000; Moreno-Hagelsieb & Collado-Vides, 2002). Operons are deduplicated by first gene (retaining the best-evidence site) and capped at **25 top-ranked operons** per regulator.

For metal-called regulators, RIIO runs a strictly read-only post-prediction classifier (`predictor/annotate/target_homeostasis.py`, **schema version 4**, rule table **`2026-12-05c`**) that maps linked gene symbols and product descriptions into **12 functional classes** (uptake, TonB energy coupling, siderophore synthesis/export/processing, heme degradation/iron release; efflux, enzymatic detoxification, metallochaperone, sequestration, storage, unspecified resistance; metal cofactor assembly; unresolved-direction transport) summarized into **5 physiological programs** (`acquisition`, `resistance`, `both`, `other`, `undetermined`). Three linking routes are reported separately and combined: (i) **local operons** (divergent and co-transcribed genes, where every metal-handling gene is shown and discordant cargo is explicitly flagged), (ii) the **proposed regulon** (from winning operator counts), and (iii) the **rebuilt regulon** (reconstructed identically from the TF's `gathered` motif). Across both distal regulon routes, a gene is linked only when the effector call names a specific element (or explicit shortlist) and the gene—or a co-operonic partner with generic cargo—names the same element; class-level distal links are recorded in `regulon_excluded` and withheld based on non-metal null calibration (Section 7.3).

---

## 6. Complete Live Runtime Parameter Table

All values below are verified directly against `predictor/params.py` (`tfop params --markdown`).

| Pipeline stage | Parameter | Production value | Source module / symbol |
|---|---|---:|---|
| Discovery | BITACORA BLASTP/HMMER E-value | `1e-5` | `discovery.bitacora:SEARCH_EVALUE` |
| Discovery | BITACORA HSP coverage (query / subject) | `0.50` / `0.50` | `discovery.bitacora:COVERAGE_QCOV`, `COVERAGE_SCOV` |
| Family classification | Signature Pfam HMMs / Competitor HMMs | `89` / `33` (`22` TF families) | `refs/tf_pfam.hmm`, `refs/competitor_pfams.hmm` |
| Family classification | Discovery prior bit-score margin | `3.0` bits | `annotate.family_rule:DISCOVERY_PRIOR_MARGIN_BITS` |
| Family classification | Weak Pfam rescue E-value / homology identity | `1e-3` / `>= 0.40` | `refs/family_signatures.json` |
| SSN cluster | Minimum best-hit identity / voting support | `0.60` / `0.50` | `annotate.homolog_selection:MIN_IDENTITY`, `assign_cluster` |
| Effector | Curated metal-binder transfer identity | `0.50` | `effector.inducer:curated_member_ion` |
| Effector | MetalNet2 minimum MSA depth | `16` | `structure.metalnet:MIN_MSA_DEPTH` |
| Effector | Neighborhood flank / near / very near | `6` genes / `500` bp / `200` bp | `annotate.neighborhood:FLANK_GENES`, `NEAR_BP`, `VERY_NEAR_BP` |
| Effector | Ligify organic homolog identity / coverage / weight | `0.99` / `0.90` / `0.886` | `effector.ligify_db:HOMOLOG_MIN_IDENTITY` |
| Operon chemistry | Divergent gap / per-gap stop / outer span | `1,000` / `300` / `8,000` bp | `effector.operon_chemistry` |
| Operon chemistry | Metal/redox downweight / suppression cutoff | `0.10` (`0.30` advisory) / `0.50` | `structure.metal_site:ligify_weight`, `effector.inducer` |
| Operator | Autoregulatory discovery window | `400` bp | `pipeline.py` |
| Operator | Homolog promoter window (upstream / downstream) | `-350` / `+30` bp | `annotate.genome_resolver:PROMOTER_UPSTREAM`, `PROMOTER_DOWNSTREAM` |
| Operator | SSN homolog sample / min SSN / BLAST fallback | `25` (`<= 60` loci) / `4` / `12` | `annotate.msa_homologs`, `pipeline.py` |
| Operator | MSA expansion trigger / min mappable orthologues | `< 8` regions / `20` | `annotate.msa_homologs` |
| Operator | Repeat geometry (half-site / spacer) | `4-9` bp / `0-21` bp | `signals.motif_finder:DEFAULT_PRIOR` |
| Operator | Seed motifs kept (`top_k`) / width tolerance (`tol`) | `8` / `3` bp | `signals.seed_selection:SeedConstruction` |
| Operator | Seed policy / hits / keep frac / pseudocount / trim IC | `cluster0` / `3-40` / `0.75` / `0.25` / `0.35` bits | `signals.seed_selection:DEFAULT_POLICY` |
| Operator rescan | Scope / per-site p-value cutoff | `intergenic` / `1e-4` | `signals.seed_selection:DEFAULT_POLICY` |
| Operator rescan | Locality priors (tier 1 / 2 / 3 / 4) | `1.0` / `0.6` / `0.35` / `0.1` | `signals.motif_rescan:DEFAULT_PRIORS` |
| Operator rescan | Top candidates reported / autoregulation cutoff | `5` / `80` bp | `report.operators`, `pipeline:AUTOREG_MAX_DISTANCE_BP` |
| Promoter positioning | Canonical spacer / elongated spacer threshold | `17` bp / `>= 18` bp | `signals.promoter:_CANONICAL_SPACER`, `_LONG_SPACER` |
| Regulon | Site-to-gene distance / intra-operon gap / operon cap | `400` bp / `150` bp / `25` | `signals.regulon` |
| Target homeostasis | Schema version / ordered rule table version | `4` / `2026-12-05c` | `annotate.target_homeostasis` |
| AF3 handoff | Exported operator loci / duplex length | `3` / `60` bp | `pipeline:AF3_TOP_LOCI`, `AF3_OPERATOR_LENGTH` |

---

## 7. Benchmark Datasets, Statistical Null Models, and Survey Evaluation

### 7.1. Reference genomes and censuses

Six RefSeq bacterial assemblies were analyzed: benchmark genomes *E. coli* K-12 MG1655 (`GCF_000005845.2`) and *S.* Typhimurium SL1344 (`GCF_000210855.2`), and survey genomes *M. tuberculosis* H37Rv (`GCF_000195955.2`), *M. avium* subsp. *hominissuis* mc² 2500 (`GCF_004345205.2`), *V. cholerae* O1 biovar El Tor N16961 (`GCF_000006745.1`), and *V. vulnificus* NBRC 15645 (`GCF_002224265.1`).

The *E. coli* K-12 reference census (**262 TFs**: 97 in the twelve studied families, 14 characterized metal sensors [10 in-family; 4 out-of-scope: CusR, PhoP, ZraR, NfeR/YqjI]) combined RegulonDB 14.5 (243 TFs, 5,840 regulatory interactions, 2,524 classical Strong/Confirmed mapped sites; Salgado et al., 2024) with 19 additional reviewed K-12 proteins carrying signature Pfam domains in UniProtKB `2026_03` (The UniProt Consortium, 2025). The *S.* Typhimurium SL1344 reference census (**111 in-family TFs**) integrated UniProtKB/Pfam annotations, the seven *S.* Typhimurium metal sensors of Osman et al. (2019a), GolS, and five TFs with tier-A mapped binding sites (FrmR, PtsJ, GolS, NsrR, EnvR). Every evaluation endpoint was scored strictly over discovered candidates with an eligible reference for that endpoint.

### 7.2. Operator coordinate scoring and exact Poisson-binomial null

Operator recovery was evaluated strictly on genomic coordinates using the site-level overlap rule of Tompa et al. (2005): a predicted operator recovers a mapped binding site of length `L` bp if the intervals share at least `⌈L / 4⌉` nucleotides (1-based closed intervals, strand ignored, zero distance margin). Statistical significance of rank-1 and top-5 recovery was computed with an exact **Poisson-binomial test** under a uniform intergenic placement null model, assigning each evaluable regulator its exact probability that a site of its median predicted operator width placed uniformly over scanned intergenic DNA satisfies the overlap criterion.

Robustness was verified across six coordinate rules:
- `≥ 1` shared nucleotide: MG1655 `6/31` (`P = 1.0 × 10⁻¹⁶`), SL1344 `2/5` (`P = 2.0 × 10⁻⁷`).
- **Primary (`≥ ⌈L/4⌉`, Tompa et al., 2005):** MG1655 `6/31` rank 1 (`0.01` expected, `P = 3.5 × 10⁻¹⁷`), `7/31` top 5 (`P = 1.5 × 10⁻¹⁵`); SL1344 `2/5` rank 1 (`< 0.01` expected, `P = 1.4 × 10⁻⁷`), `2/5` top 5 (`P = 3.4 × 10⁻⁶`).
- `≥ 50%` of shorter interval: MG1655 `5/31` (`P = 1.5 × 10⁻¹⁴`), SL1344 `2/5` (`P = 8.7 × 10⁻⁸`).
- Containment (either interval contains the other): MG1655 `4/31` (`P = 3.5 × 10⁻¹³`), SL1344 `2/5` (`P = 7.6 × 10⁻⁹`).
- Predicted operator covers entire curated site: MG1655 `2/31` (`P = 1.6 × 10⁻⁶`), SL1344 `1/5` (`P = 7.7 × 10⁻⁵`).
- Predicted operator lies inside curated site: MG1655 `2/31` (`P = 7.1 × 10⁻⁹`), SL1344 `1/5` (`P = 6.5 × 10⁻⁵`).

On the secondary SL1344 promoter-window endpoint (7 Osman et al. 2019a metal sensors, 13 target windows of 400 bp upstream of each regulated first gene), `2/7` regulators (RcnR and CueR) placed their rank-1 operator strictly inside a target promoter window (`< 0.01` expected, `P = 5.2 × 10⁻⁶`).

### 7.3. Target-homeostasis specificity control and frozen benchmark

Applying the identical `target_homeostasis` rule table to all **169 non-metal regulators** across the six genomes established chance link rates of **5.6%** on the proposed regulon (vs. 12/42 [28.6%] observed for element-resolved metal calls, one-sided exact binomial `P = 2.0 × 10⁻⁶`) and **6.7%** on the gathered-motif rebuilt regulon (vs. 14/42 [33.3%] observed, `P = 3.2 × 10⁻⁷`), whereas class-level divalent calls matched non-metal chance rates (42.9% vs. 45.6%, `P = 0.68`) and therefore abstain on distal regulon routes. Pooled across all three routes, `target_homeostasis` linked **37/66** metal calls (79 classified genes) versus **3/169** non-metal controls (local route only; two-sided Fisher's exact `OR = 70.6`, `P = 1.4 × 10⁻²¹`). Against the frozen 16-regulator benchmark (94 known target genes in *E. coli* K-12 and *S.* Typhimurium SL1344), `target_homeostasis` scored **12/16** correct, **1** partial (*E. coli* MntR→*mntP*), **0** wrong, and **3** abstained (91/94 reference genes classified with 0 wrong-side assignments).

---

## 8. Pre-Registered 60-Regulator AlphaFold 3 / SDP Structural Census

To map cluster-level SDPs onto structural interfaces of surveyed pathogen regulators, we performed a pre-registered AlphaFold 3 (Abramson et al., 2024) structural census of **60 regulators** across ArsR/SmtB (`26`), MerR (`26`), and Fur (`8`) from the four surveyed genomes (17 *M. tuberculosis* H37Rv, 22 *M. avium* mc² 2500, 10 *V. cholerae* N16961, 11 *V. vulnificus* NBRC 15645; frozen prior to SDP scoring and including *M. tuberculosis* Rv3095 before its final `2026-12-08` 3.0-bit-margin reassignment to HxlR).

- **SDP cluster assignment:** Global Needleman–Wunsch alignment (match `+2`, mismatch `−1`, gap `−4`) against every cluster consensus of the protein's family; `margin = identity(assigned) − max identity(other clusters)`. Ties within `< 0.02` were broken by the mapped `riio_kb.sqlite` SSN cluster if within `0.02` of the identity-best cluster. Primary metal-site tabulations restricted to confident assignments with **margin ≥ 0.05**.
- **Homodimer and protein–DNA modeling:** Modeled on the AlphaFold Server (`seed = 1`; `model 0` primary, models `1–4` and `pLDDT ≥ 70` as robustness checks). Metal stoichiometries used `2×` expected per-protomer reference sites (`Zn(II)` as a divalent stand-in for `Cd(II)`, `Mn(II)` for Fur Cluster 2, `Co(II)` for Nur and KmtR/NmtR variants; apo for non-metal, As(III), persulfide, [2Fe–2S], and unannotated class-only regulators; archived sequence-identical RFB16 holo Zur for the DNA-free panel of *V. cholerae* Zur in Fig. 9C). Protein–DNA complexes folded each dimer in its DNA-binding state (apo for ArsR/SmtB and non-metal MerR; holo for metal-called MerR and Fur) on a native **60-bp duplex** (`±30 bp`) centered on the highest-ranked vetted RIIO predicted operator (top 10 checked for intergenic promoter context `≤ 300 bp` upstream of a gene start and absence of intrinsic-terminator hairpins; 52/60 rank-1, 8/60 rank-2/3).
- **Contact cutoffs and docking confidence:** Primary coordinating ligands: protein N/O/S within **3.0 Å** of modeled ion; exploratory second shell: non-ligand heavy atoms within **7.0 Å** of regulatory ion; DNA base contacts: protein heavy atoms within **3.5 Å** of DNA base atoms (pooled across protomers). Docking confidence used **`pDNA ipTM ≥ 0.50`** (mean AlphaFold 3 chain-pair ipTM averaged across all four protomer–DNA-strand pairs; passed by **10/60** complexes: 7/26 ArsR/SmtB, 2/26 MerR, 1/8 Fur; **34/41** base-contacting positions inside consensus recognition-helix windows: ArsR α4 columns 38–52, MerR α2 columns 13–23, Fur α4 columns 52–66).
- **Duplex-length and specificity controls:** Six representative complexes spanning all three families (one above and one below `pDNA ipTM = 0.50` per family) were refolded on nested **32–48 bp** native duplexes (`≥ 5` native flanking bp per side) paired with composition-matched site-scrambled controls (positional identity `≤ 50%` to site and reverse complement). A site-centered pose recurred on both native and scrambled controls in 5/6 pairs (and scrambled duplexes scored higher in 2/3 pairs of a trimming pilot). Accordingly, AlphaFold 3 complexes are interpreted strictly as structural interface hypotheses sharing evolutionary signal with the SSNs/SDPs rather than *in silico* validation of operator specificity or metal stoichiometry.

---

## 9. References

- Abramson, J., et al. (2024). Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature*, 630, 493–500. https://doi.org/10.1038/s41586-024-07487-w
- Camacho, C., et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics*, 10, 421. https://doi.org/10.1186/1471-2105-10-421
- Campbell, D. R., et al. (2007). Mycobacterial cells have dual nickel-cobalt sensors: sequence relationships and metal sites of metal-responsive repressors are not congruent. *Journal of Biological Chemistry*, 282(44), 32298–32310. https://doi.org/10.1074/jbc.M703451200
- d’Oelsnitz, S., Love, J. D., Ellington, A. D., & Ross, D. (2024a). Ligify: automated genome mining for ligand-inducible transcription factors. *ACS Synthetic Biology*, 13(8), 2577–2586. https://doi.org/10.1021/acssynbio.4c00372
- d’Oelsnitz, S., Stofel, S. K., Love, J. D., & Ellington, A. D. (2024b). Snowprint: a predictive tool for genetic biosensor discovery. *Communications Biology*, 7, 163. https://doi.org/10.1038/s42003-024-05849-8
- Eddy, S. R. (2011). Accelerated profile HMM searches. *PLoS Computational Biology*, 7(10), e1002195. https://doi.org/10.1371/journal.pcbi.1002195
- Finn, R. D., et al. (2014). Pfam: the protein families database. *Nucleic Acids Research*, 42(D1), D222–D230. https://doi.org/10.1093/nar/gkt1223
- LaFleur, T. L., Hossain, A., & Salis, H. M. (2022). Automated model-predictive design of synthetic promoters to control transcriptional profiles in bacteria. *Nature Communications*, 13, 5159. https://doi.org/10.1038/s41467-022-32829-5
- Larralde, M., & Zeller, G. (2023). PyHMMER: a Python library binding to HMMER for efficient sequence analysis. *Bioinformatics*, 39(5), btad214. https://doi.org/10.1093/bioinformatics/btad214
- Mirdita, M., et al. (2022). ColabFold: making protein folding accessible to all. *Nature Methods*, 19, 679–682. https://doi.org/10.1038/s41592-022-01488-1
- Moreno-Hagelsieb, G., & Collado-Vides, J. (2002). A powerful non-homology method for the prediction of operons in prokaryotes. *Bioinformatics*, 18(Suppl. 1), S329–S336. https://doi.org/10.1093/bioinformatics/18.suppl_1.s329
- Osman, D., et al. (2019). Bacterial sensors define intracellular free energies for correct enzyme metalation. *Nature Chemical Biology*, 15, 241–249. https://doi.org/10.1038/s41589-018-0211-4
- Salgado, H., Moreno-Hagelsieb, G., Smith, T. F., & Collado-Vides, J. (2000). Operons in *Escherichia coli*: genomic analyses and predictions. *PNAS*, 97(12), 6652–6657. https://doi.org/10.1073/pnas.110147297
- Salgado, H., et al. (2024). RegulonDB v12.0: a comprehensive resource of transcriptional regulation in *E. coli* K-12. *Nucleic Acids Research*, 52(D1), D255–D264. https://doi.org/10.1093/nar/gkad1072
- Steinegger, M., & Söding, J. (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*, 35, 1026–1028. https://doi.org/10.1038/nbt.3988
- The UniProt Consortium. (2025). UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research*, 53(D1), D609–D617. https://doi.org/10.1093/nar/gkae1010
- Tompa, M., et al. (2005). Assessing computational tools for the discovery of transcription factor binding sites. *Nature Biotechnology*, 23, 137–144. https://doi.org/10.1038/nbt1053
- Vizueta, J., Sánchez-Gracia, A., & Rozas, J. (2020). BITACORA: a comprehensive tool for the identification and annotation of gene families in genome assemblies. *Molecular Ecology Resources*, 20(5), 1445–1452. https://doi.org/10.1111/1755-0998.13202
- Zhang, F., Cheng, Y., Xue, B., Gao, Y., Liu, Y., & Wang, C. (2024). MetalNet2: an enhanced server for predicting metal-binding sites in proteomes. *National Science Review*, 11(12), nwae391. https://doi.org/10.1093/nsr/nwae391
