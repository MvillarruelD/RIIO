"""Fetch MetalNet2 assets from their pinned sources and verify the downloaded bytes."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory
from zipfile import ZipFile

ASSETS = Path(__file__).with_name("metalnet-assets.json")
MODELS = {
    "model_1.zip": ("1Qihh1iqIosVKZO0-OH800qj0eXAvCfMu", "model/train"),
    "model_2.zip": ("1GSOpS0AFeraaRUTWoFQS-hiVNh1p8Azr", "extra/train"),
}
ESM_BASE = "https://dl.fbaipublicfiles.com/fair-esm"


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def verified(path, expected):
    return path.is_file() and path.stat().st_size == expected["bytes"] and digest(path) == expected["sha256"]


def install_checkpoints(spec):
    torch_home = os.environ.get("TORCH_HOME") or Path(
        os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    ) / "torch"
    cache = Path(torch_home).expanduser() / "hub/checkpoints"
    cache.mkdir(parents=True, exist_ok=True)
    for name, expected in spec.items():
        target = cache / name
        if verified(target, expected):
            continue
        partial = target.with_suffix(".pt.part")
        section = "regression" if name.endswith("-contact-regression.pt") else "models"
        if partial.exists() and partial.stat().st_size >= expected["bytes"] and not verified(partial, expected):
            partial.unlink()
        if not verified(partial, expected):
            subprocess.run(
                ["curl", "--fail", "--location", "--retry", "3", "--continue-at", "-",
                 "--output", str(partial), f"{ESM_BASE}/{section}/{name}"],
                check=True,
            )
        if not verified(partial, expected):
            raise ValueError(f"Size or SHA-256 mismatch for {name}")
        partial.replace(target)


def install_archive(engine, cache, name, expected):
    drive_id, relative_dir = MODELS[name]
    destination = engine / relative_dir
    if all(verified(destination / rel, check) for rel, check in expected.items()):
        return
    archive = cache / name
    if not archive.is_file():
        import gdown
        if not gdown.download(id=drive_id, output=str(archive), resume=True):
            raise RuntimeError(f"Google Drive did not return {name}")
    destination.mkdir(parents=True, exist_ok=True)
    with ZipFile(archive) as bundle, TemporaryDirectory(dir=destination) as temp:
        staging = Path(temp)
        entries = [(Path(member.filename).as_posix(), member) for member in bundle.infolist()]
        for relative, check in expected.items():
            # Upstream archives may have an enclosing directory. Only copy verified files.
            matches = [member for path, member in entries
                       if path == relative or path.endswith("/" + relative)]
            if len(matches) != 1 or matches[0].file_size != check["bytes"]:
                raise ValueError(f"Missing, ambiguous or wrong-sized model file in {name}: {relative}")
            target = staging / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            with bundle.open(matches[0]) as source, target.open("wb") as output:
                shutil.copyfileobj(source, output)
            if not verified(target, check):
                raise ValueError(f"SHA-256 mismatch in {name}: {relative}")
        for relative in expected:
            target = destination / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            (staging / relative).replace(target)


def write_settings(path, engine, python):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    current = path.read_text(encoding="utf-8-sig").splitlines() if path.is_file() else []
    retained = [
        line for line in current
        if not re.match(r"\s*(?:export\s+)?(?:METALNET_PYTHON|METALNET2_DIR)\s*=", line)
    ]
    with NamedTemporaryFile(dir=path.parent, mode="w", encoding="utf-8", delete=False) as temporary:
        temporary.write("\n".join(retained + [
            f'METALNET_PYTHON="{python}"', f'METALNET2_DIR="{engine}"',
        ]) + "\n")
    Path(temporary.name).replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("engine", type=Path)
    parser.add_argument("--write-settings", nargs=2, metavar=("SETTINGS", "PYTHON"))
    args = parser.parse_args()
    if args.write_settings:
        write_settings(args.write_settings[0], args.engine, args.write_settings[1])
        return
    checksums = json.loads(ASSETS.read_text(encoding="utf-8"))
    cache = args.engine / ".riio-downloads"
    cache.mkdir(exist_ok=True)
    for name, expected in checksums["archives"].items():
        install_archive(args.engine, cache, name, expected)
    install_checkpoints(checksums["checkpoints"])


if __name__ == "__main__":
    main()
