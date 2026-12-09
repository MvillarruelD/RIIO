# RIIO — bacterial TF operators, effectors and regulons

RIIO takes a bacterial transcription-factor protein and predicts its DNA operators, binding motif,
possible effector (inducer or corepressor), target homeostasis program, promoter occlusion and regulon.
Start with one protein, a supplied protein list,
a genome accession, or local genome/proteome files. Genome inputs use BITACORA discovery before
entering the same per-TF prediction core. Protein lists are predicted as supplied.

Computational outputs are hypotheses for experimental prioritization. See [LICENSE](LICENSE) and
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
The distribution remains `tf-operator-predictor`, the Python package `predictor`, and the commands
`tfop` and `tfop-gui`. This repository is the RIIO v1.0.0 pipeline.

## Install and check

Ubuntu 22.04/24.04, with micromamba, mamba or conda available:

```bash
git clone https://github.com/MvillarruelD/RIIO.git
cd RIIO
bash env/install_linux.sh --with-riio
conda activate riio-engines
tfop setup
tfop selftest
```

The installer creates a native engine environment, pins BITACORA and applies the tracked patches.
It uses no Windows paths or WSL bridge on Linux. Optional folding and MetalNet2 are separate components.
See [Ubuntu installation](docs/INSTALL_LINUX.md) for micromamba, fonts and headless use.

Windows:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install ".[genome,gui]"
tfop setup
tfop selftest
```

Run those commands in a checkout. Install native BLAST+, MMseqs2 and NCBI Datasets as described in
[Windows installation](docs/INSTALL_WINDOWS.md). BITACORA requires WSL Ubuntu for Windows;
you can also run the entire application inside WSL. macOS is best effort: the Python core and
native engine adapter are portable, but the Ubuntu installer/CI do not certify macOS.

## Choose your starting point

| Starting point | Command | GUI | Python API |
|---|---|---|---|
| Single protein / one-record FASTA / protein accession | `tfop predict protein.faa --name MyTF` | Single TF | `predict()` |
| Supplied protein list | `tfop batch proteins.faa --out runs/list` | Protein list | `predict_many()` |
| Genome accession | `tfop genome GCF_000005845.2 --out runs/ecoli` | Genome scan | `run_genome()` |
| Local genome + GFF3 | `tfop genome --fasta genome.fna --gff genome.gff --out runs/local` | Genome scan | `run_genome()` |
| Local GenBank | `tfop genome --genbank genome.gbff --out runs/genbank` | Genome scan | `run_genome()` |
| Local proteome for discovery | `tfop genome --proteome proteins.faa --out runs/proteome` | Genome scan | `run_genome()` |
| Lightweight Pfam census | `tfop scan proteins.faa --out runs/census` | Genome scan → Quick census | `discover(..., census_only=True)` |

Local proteome discovery filters candidates. Use `batch` when every supplied protein must be predicted.
Accession TSV inputs require an `accession` column. Protein/genome accession retrieval needs network
access; `--offline` uses cached data. [Entry points](docs/ENTRY_POINTS.md) explains context and resume behavior.

## Outputs and rebuilding

Multi-protein runs use one layout: `manifest.csv`, `fastas/`, `jobs/<TF>/`, `logs/`, `discovery/`,
`summary.tsv`, `RUN_REPORT.html`, supplementary XLSX/TSV tables, and `af3/`.
Open a TF's `REPORT.html` for its detailed evidence and the run report for the linked candidate table.
Discovery reports retain candidates, coordinates and engine/profile provenance; available raw BITACORA
tables remain in the run's discovery directory. Failed and unrun candidates stay visible.

```bash
tfop report runs/ecoli
tfop af3 runs/ecoli --format both --top-n 3
```

These commands rebuild exports from existing files without prediction. They leave existing per-TF bundles
unchanged. AF3 exports include apo, operator-bound and applicable metal-bound jobs in AF Server and local
AF3 formats; chemical analogues and unresolved export cases are recorded in the manifest.
See [reports](docs/REPORTS.md), [AF3](docs/AF3.md) and the [bundle contract](docs/REPORT_FILE_CONTRACT.md).

## GUI and remote use

```bash
tfop gui          # same program as tfop-gui; identical on Windows, Linux and WSL
```

The launcher uses the first free port from 8501 (it prints the address), opens your browser when it can,
and listens on this computer only. `--port 8600` fixes the port, `--no-browser` suppresses the window,
and any other `--server.*` flag is passed through to Streamlit.

The workspace offers Genome scan, Protein list and Single TF. The two multi-protein routes use the same
runner as `tfop genome` and `tfop batch`, so a run started in either place can be opened or continued in
the other: **Saved runs** lists earlier runs, or open a folder by path, and **Reproduce in a terminal**
prints the matching `tfop` command (quoted for PowerShell on Windows, POSIX shells elsewhere; shown only
when the folder's recorded inputs allow an exact rebuild). Results show a ledger of calls with the stored
inducer class (metal, redox, organic, or unresolved, which is never drawn as organic), a per-family chart,
the full per-TF report, and report, spreadsheet and AF3 downloads. Production discovery needs BITACORA; the
page says so and falls back to the Pfam census when it is missing.

Over SSH no browser is opened. Run `tfop gui --no-browser --port 8501` on the server, forward the port with
`ssh -L 8501:127.0.0.1:8501 user@host`, and open `http://localhost:8501` locally. Keep the complete report
directory together so relative links resolve.

## Engines and troubleshooting

| Component | Purpose | Required when |
|---|---|---|
| pyhmmer | Pfam family classification | Core Python install |
| BLAST+ | Genome/locus resolution and BITACORA search | Full prediction / production discovery |
| MMseqs2 | Homolog and SSN search | Full prediction |
| NCBI Datasets | Genome retrieval | Uncached genome accession |
| Perl + HMMER + patched BITACORA | Candidate discovery | Production genome/proteome entry |
| MetalNet2 | Optional metal-site evidence | Opt-in installed source |
| ESMFold adapter + token | Optional apo fold | `--fold` |

Run `tfop audit` for data/cache locations and `tfop setup` for resolved engine paths. Missing BITACORA
blocks production discovery; the Pfam fallback is explicit and recorded. A missing optional source
abstains rather than supplying invented evidence. Native Linux paths go into `.env`; quoted paths with
spaces are supported. Engine keys, patch repair, fallback provenance and installation fixes are listed
in [ENGINES](docs/ENGINES.md). The packaged reference database needs no separate download.

A reused output directory must match the input fingerprint. Use a new `--out` for changed inputs.
For malformed or ambiguous input, check the error and the source annotation rather than forcing a family.
For incomplete predictions, inspect `logs/<TF>.log`; the CLI returns nonzero for failed/timed-out candidates.

## Reproduce the research outputs

Canonical datasets remain pinned to their frozen prediction commits. Rebuild report and AF3 exports
from their existing bundles; do not re-predict them during an export-only update. The companion analysis
workspace holds manuscript figures, tables, document/share builders and the release exporter.
Generic/released-data tests are separate from real external-engine discovery and online prediction
integration. A configured CI job is not evidence that a remote run has passed.

```bash
python -m pip install ".[dev]"
pytest -ra
pytest -ra -m released_data
```

CI runs generic/unit and GUI rerun tests on Ubuntu and Windows. Its required `e2e-linux` job installs
real engines and completes single, batch, local-genome and accession predictions with online K-12
context, then validates bundles, report links and both AF3 formats. Run the same integration locally
with `python tools/linux_e2e.py --out /tmp/riio-e2e-fresh`; it requires network and a fresh destination.
See [Ubuntu verification](docs/INSTALL_LINUX.md#verify-real-engines-and-complete-predictions).

Cite the associated study and record the RIIO release, predictor commit, reference-data fingerprint and
run-input provenance. Full algorithmic, database, benchmark, and AlphaFold 3 / SDP census methods are
documented in [METHODS.md](docs/METHODS.md) (see also `tfop params --markdown` for the live runtime
parameter table, [DATA_FLOW.md](docs/DATA_FLOW.md), [TESTING.md](docs/TESTING.md), and
[DISTRIBUTION.md](docs/DISTRIBUTION.md)).
