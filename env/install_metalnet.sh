#!/usr/bin/env bash
# Install MetalNet2 on Linux/WSL after RIIO, or use install_linux.sh --with-metalnet.
set -euo pipefail

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
settings="${PREDICTOR_ENV_FILE:-$repo/.env}"
manager=""
riio_python=""
commit=73841055b720c25289422e5480afe6f4b19a4dad
engine="${METALNET2_DIR:-$repo/env/tools/metalnet2}"
prefix="${RIIO_METALNET_PREFIX:-$repo/env/tools/metalnet-env}"

while [ "$#" -gt 0 ]; do
  case "$1" in
    --settings-file|--conda|--riio-python)
      [ "$#" -ge 2 ] || { printf '%s requires a value\n' "$1" >&2; exit 2; }
      case "$1" in
        --settings-file) settings="$2" ;;
        --conda) manager="$2" ;;
        --riio-python) riio_python="$2" ;;
      esac
      shift 2 ;;
    -h|--help)
      printf '%s\n' 'Usage: bash env/install_metalnet.sh [--settings-file PATH] [--conda EXE] [--riio-python EXE]'
      exit 0 ;;
    *) printf 'Unknown option: %s\n' "$1" >&2; exit 2 ;;
  esac
done

[ "$(uname -s)" = Linux ] && [ "$(uname -m)" = x86_64 ] || {
  echo "The pinned MetalNet2 environment requires x86-64 Linux/WSL." >&2; exit 1; }
if [ -z "$manager" ]; then
  for candidate in micromamba mamba conda "$HOME/miniforge3/bin/mamba" "$HOME/miniconda3/bin/conda"; do
    if command -v "$candidate" >/dev/null; then manager="$(command -v "$candidate")"; break; fi
  done
fi
[ -n "$manager" ] || { echo "Install RIIO with install_linux.sh --miniforge --with-riio --with-metalnet." >&2; exit 1; }
riio_python="${riio_python:-$(command -v python || command -v python3 || true)}"
[ -n "$riio_python" ] && "$riio_python" -c 'import predictor; import openpyxl' || {
  echo "Activate the RIIO environment or pass --riio-python." >&2; exit 1; }

mkdir -p "$(dirname "$engine")" "$(dirname "$prefix")"
engine="$(cd "$(dirname "$engine")" && pwd)/$(basename "$engine")"
prefix="$(cd "$(dirname "$prefix")" && pwd)/$(basename "$prefix")"
if [ ! -d "$engine/.git" ]; then
  git clone https://github.com/wangchulab/MetalNet2.git "$engine"
fi
if [ "$(git -C "$engine" rev-parse HEAD)" != "$commit" ]; then
  git -C "$engine" fetch origin "$commit"
  git -C "$engine" checkout --detach "$commit"
fi
git -C "$engine" diff --quiet HEAD -- || {
  echo "MetalNet2 checkout contains tracked edits. Use a clean METALNET2_DIR." >&2; exit 1; }

spec="$repo/env/metalnet-environment.yml"
stamp="$prefix/.riio-metalnet-env-sha256"
spec_hash="$(sha256sum "$spec" | cut -d' ' -f1)"
# Recreate the environment when its spec changed. `conda env update` takes no --yes, and an update can
# leave packages the new spec no longer lists. Only a prefix this script created (stamp present) or an
# unfinished one (no python) is removed; any other existing folder stops the install.
if [ -e "$prefix" ] && [ "$(cat "$stamp" 2>/dev/null)" != "$spec_hash" ]; then
  if [ -f "$stamp" ] || [ ! -x "$prefix/bin/python" ]; then
    rm -rf -- "$prefix"
  else
    echo "$prefix exists and was not created by this installer. Set RIIO_METALNET_PREFIX to a new folder." >&2
    exit 1
  fi
fi
if [ ! -x "$prefix/bin/python" ]; then
  "$manager" env create -y --prefix "$prefix" --file "$spec"
  printf '%s\n' "$spec_hash" > "$stamp"
fi
"$prefix/bin/python" -m pip check

"$prefix/bin/python" "$repo/env/install_metalnet_assets.py" "$engine"
# Confirm both archived ensembles load in the pinned environment.
"$prefix/bin/python" - "$engine" <<'PYCODE'
from pathlib import Path
from sys import argv

from autogluon.tabular import TabularPredictor
import esm
import torch

engine = Path(argv[1])
TabularPredictor.load(str(engine / "model/train/MetalNet_AutogluonModels"))
TabularPredictor.load(str(engine / "extra/train/MetalNet_metal_type_AutogluonModels"))
print(f"MetalNet2 model load OK (PyTorch {torch.__version__})")
PYCODE

METALNET_PYTHON="$prefix/bin/python" METALNET2_DIR="$engine" PREDICTOR_ENV_FILE="$settings" \
  "$riio_python" -m predictor.run_cli setup
METALNET_PYTHON="$prefix/bin/python" METALNET2_DIR="$engine" PREDICTOR_ENV_FILE="$settings" \
  "$riio_python" -m predictor.structure.metalnet --self-test
METALNET_PYTHON="$prefix/bin/python" METALNET2_DIR="$engine" PREDICTOR_ENV_FILE="$settings" \
  "$riio_python" -c 'from predictor.structure.metalnet import status; result = status(); raise SystemExit(0 if result["ready"] else result["detail"])'

"$riio_python" "$repo/env/install_metalnet_assets.py" "$engine" --write-settings "$settings" "$prefix/bin/python"
