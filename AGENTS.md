# Agent Guide — RIIO (`tf-operator-predictor`)

This repository contains the RIIO bacterial transcription-factor prediction pipeline
(package `predictor`, CLI `tfop`, web UI `tfop-gui`).

## Core Principles

1. **Single production prediction path.** Every protein runs through `predictor.pipeline.run_novel`
   (`predictor.api.predict`). Do not add algorithm-selecting environment variables, family-specific
   scoring branches, or truth-dependent shortcuts. `RunConfig` controls only reachability/cost
   (`allow_online`, `allow_folds`, `allow_colabfold`, `allow_metalnet`, `emit_af3_jobs`).
2. **Computational predictions are hypotheses.** Effector calls, operator sites, regulons, target
   homeostasis programs, and AlphaFold 3 export complexes are computational hypotheses for
   experimental prioritization, never experimental confirmation.
3. **Immutable reference data.** Everything under `predictor/data/` (`riio_kb.sqlite`, `MANIFEST.json`,
   Pfam HMMs, SSN cluster FASTAs) is read-only at runtime. Caches belong under the platform user cache
   (`XDG_CACHE_HOME` / `platformdirs`), and results belong under `PREDICTOR_OUTPUT_DIR` or `--out`.
4. **Evidence retention and no circular feedback.** Every effector source (`ssn_cluster`, `coordination`,
   `metalnet`, `neighborhood`, `ligify_db`, `operon_chem`) is retained side-by-side in `dossier["inducers"]["calls"]`.
   Downstream regulon and handler-gene annotations are reported independently and never fed back to
   re-rank operators or effectors.
5. **Terminology and notation.** Use *effector* (covering both inducers and corepressors) and *SSN cluster*
   in user-facing text and reports. Use IUPAC oxidation-state notation (`Zn(II)`, `Cu(I)`, `Fe(II)`,
   `As(III)`, `MoO4(2-)`) in display layers via `predictor.effector.inducer_vocab.format_ion_iupac`;
   keep internal vocabulary tokens stable for downstream parsers and AlphaFold 3 exports.
6. **Secrets and portability.** Never commit `.env` or personal credentials/paths. Keep all defaults
   portable across Linux and Windows.

## Verification Checklist Before Committing

```bash
ruff check predictor tests tools
pytest -q
pytest -q -m "released_data and not network"
python tools/build_data_manifest.py --check
```

For packaging or entry-point changes, also run:

```bash
python tools/release_check.py --selftest-timeout 120
```

## Architecture Quick Map

- `predictor/api.py`, `predictor/run_cli.py`, `predictor/gui_app.py`: public Python API, CLI, and Streamlit UI.
- `predictor/pipeline.py`: single-TF prediction orchestrator (`run_novel`).
- `predictor/genome_run.py`, `predictor/annotate/genome_scan.py`, `predictor/annotate/family_rule.py`:
  genome/proteome discovery (BITACORA + Pfam signature/competitor confirmation).
- `predictor/kb_db.py`, `predictor/data/riio_kb.sqlite`: read-only knowledge database with per-record provenance.
- `predictor/effector/`: effector inference, chemical identity, IUPAC formatting, operon chemistry.
- `predictor/motifs/`, `predictor/signals/`: conservation-first operator discovery, seed selection, genome rescan, regulon reconstruction.
- `predictor/annotate/target_homeostasis.py`: post-prediction metal-homeostasis program classification (local, proposed regulon, and gathered-motif reconstructed regulon routes).
- `predictor/report/`: bundle writer (`outputs.py`), HTML reports (`render_report.py`, `run_report.py`, `run_page.py`), ranked operator table (`operators.py`).
- `predictor/structure/`: coordination-site gate (`metal_site.py`), MetalNet2 adapter, AlphaFold 3 export (`af3_export.py`, `af3_jobset.py`).
