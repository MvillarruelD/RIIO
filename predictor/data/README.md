# Packaged reference data

This directory is the immutable data layer used by `tf-operator-predictor`. It is included in source
distributions and wheels; runtime code must never write here. Machine-local derived files belong under
the cache reported by `tfop audit`, while prediction bundles belong under `PREDICTOR_OUTPUT_DIR` (or
`./results` by default).

## What an installed user downloads

The package installer downloads this database together with the Python code. There is no separate
database command, build step, or first-run reference download. The packaged immutable reference data
tree ships inside the wheel (`riio_kb.sqlite`, Pfam HMMs, and SSN cluster FASTAs); exact byte sizes
and SHA-256 checksums are tracked in `MANIFEST.json`.

Query-specific genomes and homolog promoter regions are different: the pipeline retrieves them from
NCBI on demand and stores reusable copies in the writable cache. It does not ask each user to download a
global genome mirror.

MetalNet2 (~6 GB weights) is intentionally outside the package; it adds optional family-agnostic
metal-site evidence and is not a prerequisite for a standard prediction. `tfop audit` reports the core
database; `tfop setup` reports the tools and extras.

## Layout

- `riio_kb.sqlite` — unified read-only knowledge database holding SSN cluster anchors, cluster label
  overrides, accession-to-cluster map, curated metal binders, TF reference records, Pfam-to-family map,
  and ranked literature operator sites with per-record source and citation provenance.
- `refs/` — Pfam HMM libraries (`tf_pfam.hmm`, `competitor_pfams.hmm`), signature/competitor rules
  (`family_signatures.json`, `metal_signatures.json`), curated TF FASTA/metadata, and `ligify_db.json.gz`.
- `ssn/clusters/` — 71 cluster FASTAs spanning the 12 supported SSN families.
- `ssn/database/` — family member search FASTAs and report-only cluster display names.
- `schemas/` — JSON Schemas for the legacy reference interchange formats.
- `MANIFEST.json` — file sizes, SHA-256 digests, record counts, and database release metadata. Regenerate
  it with `python tools/build_data_manifest.py` after an intentional data update.

## Stability and provenance

`MANIFEST.json` is the database release boundary. A production result should record the package version;
the manifest digest then identifies the exact reference bytes behind it. Family labels use the canonical
strings exposed by `predictor.annotate.ssn_clusters.FAMILIES`.

The JSON files are ordinary UTF-8 and the FASTAs are standard text, so they can be used independently of
the pipeline. Programmatic users should prefer the read-only loaders in `predictor.annotate.family_kb`,
`known_operators`, and `ssn_clusters`, which preserve normalization and overlap-resolution rules.

## Updating the database

Database construction and benchmarking are deliberately outside the runtime path. Build and validate a
candidate release in the research workspace, run the full test suite and database integrity checks, copy
only the accepted immutable artifacts here, regenerate `MANIFEST.json`, and review the data diff before
release. Never promote HTTP caches, holdout FASTAs, logs, structure predictions, or benchmark outputs.
