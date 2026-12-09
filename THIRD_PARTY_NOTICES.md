# Third-party credit and licence scope

The root MIT licence covers original RIIO software. It does not replace the licences of third-party
components, reference databases, model weights, executables, or service outputs.

## Reference data: the knowledge database

Every reference record the predictor reads lives in one file, `predictor/data/riio_kb.sqlite`. Its `source`
table names each upstream with the licence read on that source's own site (2026-11-30). Its `citation`
table resolves every record to the primary paper (PMID/DOI) where one resolves, else to the source record.
The `evidence` and `operator_site` tables link each claim to both, with a rank on the pre-registered evidence
ladder. `python -m predictor.kb_db` is not needed to read them; any SQLite client can.

| Source | What RIIO holds from it | Licence / terms (as stated by the source) | Distribution note |
|---|---|---|---|
| [UniProtKB](https://www.uniprot.org/) | Accessions, sequences, binding features, annotations of anchors, binders and TF records | CC BY 4.0 ([licence](https://www.uniprot.org/help/license)) | Attribution |
| [RCSB PDB / wwPDB](https://www.rcsb.org/) | Structure identifiers and bound metals | CC0 1.0 ([usage policy](https://www.rcsb.org/pages/usage-policy)) | Free |
| [Pfam / InterPro](https://www.ebi.ac.uk/interpro/) | `tf_pfam.hmm` family models, Pfam family calls | CC0 1.0 ([licence](https://www.ebi.ac.uk/interpro/about/license/)) | Free |
| [NCBI RefSeq / GenBank](https://www.ncbi.nlm.nih.gov/) | Protein identifiers | NCBI places no restriction on its records | Free |
| [Europe PMC](https://europepmc.org/) | Bibliographic metadata used to resolve citations | Metadata | Free |
| [PRODORIC](https://www.prodoric.de/) | Operator sites, effectors | CC BY-NC 4.0 | Attribution |
| [RegulonDB](https://regulondb.ccg.unam.mx/) | *E. coli* operator sites, effectors, regulon | Cite Tierrafría et al. (2022) | Attribution |
| [CollecTF](https://collectf.umbc.edu/) | Operator sites | Cite Kiliç et al. (2014) | Attribution |
| [DBTBS](https://dbtbs.hgc.jp/) | *B. subtilis* operator sites | Cite Sierro et al. (2008) | Attribution |
| [GroovDB](https://groov.bio/) | Ligands with SMILES, DOI and assay | Cite d'Oelsnitz et al. (2026) | Attribution |
| [Ligify](https://github.com/groov-bio/ligify-ui) | Published sensor predictions (`ligify_db.json.gz`, a separate file) | MIT, © 2025 ligify; notice in `LICENSES/Ligify-MIT.txt` | Attribution; predictions only (never evidence above rank I5) |
| Metalloregulator-mining / SSN survey project | SSN clades, clade FASTAs, figure captions, the curation sheet | MIT, © 2026 Johnma J. Rondón and contributors; notice in `LICENSES/Metalloregulator-mining-MIT.txt` | Attribution |
| Project curation (curated metalloregulator operator & effector sets) | TF records, curated operators, SSN-cluster label seeds | CC BY 4.0 (project data) | Integrator records collapse into their upstream sources |

### How to cite the data sources
Each source's own reference paper, resolved by title through Europe PMC (also in the database: `source.citation_id`).

| Source | Cite |
|---|---|
| RegulonDB | Tierrafría VH et al. RegulonDB 11.0. *Microb Genom* 2022. PMID 35584008, doi:10.1099/mgen.0.000833 |
| PRODORIC | PRODORIC: state-of-the-art database of prokaryotic gene regulation. *Nucleic Acids Res* 2022. PMID 34850133, doi:10.1093/nar/gkab1110 |
| CollecTF | CollecTF: a database of experimentally validated transcription factor-binding sites in Bacteria. *Nucleic Acids Res* 2014. PMID 24234444, doi:10.1093/nar/gkt1123 |
| DBTBS | DBTBS: a database of transcriptional regulation in *Bacillus subtilis* containing upstream intergenic conservation information. *Nucleic Acids Res* 2008. PMID 17962296, doi:10.1093/nar/gkm910 |
| GroovDB | groovDB in 2026: a community-editable database of small molecule biosensors. *Nucleic Acids Res* 2026. PMID 41171132, doi:10.1093/nar/gkaf1074 |
| Ligify | Ligify: automated genome mining for ligand-inducible transcription factors. *ACS Synth Biol* 2024. PMID 39029917, doi:10.1021/acssynbio.4c00372; and Ligify 2.0. *Nucleic Acids Res* 2026. PMID 42087555, doi:10.1093/nar/gkag458 |
| UniProt | UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Res* 2025. PMID 39552041, doi:10.1093/nar/gkae1010 |
| InterPro / Pfam | InterPro: the protein sequence classification resource in 2025. *Nucleic Acids Res* 2025. PMID 39565202, doi:10.1093/nar/gkae1082 |
| RCSB PDB | Updated resources for exploring experimentally-determined PDB structures and Computed Structure Models at the RCSB Protein Data Bank. *Nucleic Acids Res* 2025. PMID 39607707, doi:10.1093/nar/gkae1091 |

Every individual record also carries its own primary citation (the paper behind that site or claim) in the
database's `citation` table; 89% resolve to a paper.

## Software and services

| Component | Use and credit | Distribution and terms |
|---|---|---|
| [BITACORA](https://github.com/molevol-ub/bitacora) | Vizueta, Sánchez-Gracia and Rozas; separate discovery engine | Engine not bundled. Upstream-derived GPL-3.0-only component documented where shipped; full licence in `LICENSES/BITACORA-GPL-3.0.txt`. |
| [MetalNet2](https://github.com/wangchulab/MetalNet2) | Wang laboratory / upstream authors; metal-site prediction | External checkout and weights not bundled. |
| [MMseqs2](https://github.com/soedinglab/MMseqs2) | Steinegger, Söding and contributors; sequence search | External executable, not bundled. |
| [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/), [Datasets](https://www.ncbi.nlm.nih.gov/datasets/) | NCBI; sequence search and genome acquisition | External executables and remotely retrieved records, not bundled. |
| [HMMER / pyhmmer](https://pyhmmer.readthedocs.io/) | Eddy / HMMER team; Larralde / pyhmmer contributors | Installed as a dependency. |
| [Rhea](https://www.rhea-db.org/), [ChEBI](https://www.ebi.ac.uk/chebi/) | Reaction and chemical annotations | Online lookup and cached evidence; upstream terms apply. |
| ESMFold / AlphaFold services | Upstream software, model and service authors | Optional adapter; no weights, binaries or credentials distributed. |

Method inspiration is distinct from copied code. Python dependencies retain their own notices. No claim
of inventing those methods or owning upstream data is made.
