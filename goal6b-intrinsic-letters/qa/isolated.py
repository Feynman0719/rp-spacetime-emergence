#!/usr/bin/env python3
"""Replay from only the delivered inventory and an existing dependency installation."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PY = [sys.executable, "-B"]


def main():
    if len(sys.argv) != 1:
        raise SystemExit("This script takes no arguments.")
    subprocess.run(PY+["qa/manifest.py"], cwd=ROOT, check=True)
    manifest = ROOT/"MANIFEST.sha256"
    packages = os.environ.get("VIB_PACKAGES")
    pack = Path(packages) if packages else ROOT.parent/"lean-I-V/.lake/packages"
    if not pack.is_dir():
        pack = ROOT/"lean/.lake/packages"
    if not pack.is_dir():
        raise SystemExit("An existing build of the pinned dependencies is required.")
    scratch = ROOT/".scratch"
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="isolated-", dir=scratch) as working:
        stage = Path(working)
        for entry in manifest.read_text().splitlines():
            _, name = entry.split("  ", 1)
            src = ROOT/name
            dst = stage/name
            if (not src.is_file() or src.is_symlink() or
                    not dst.resolve().is_relative_to(stage)):
                raise ValueError("Invalid inventory entry")
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(src,dst)
        shutil.copy(manifest, stage/manifest.name)
        if (stage/".scratch").exists():
            raise ValueError("Stale build directory")
        subprocess.run(PY+["qa/manifest.py"], cwd=stage, check=True)
        proc = subprocess.run(PY+["qa/reproduce.py"], cwd=stage, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT,
                              env={**os.environ, "VIB_PACKAGES": str(pack.resolve()),
                                   "PYTHONDONTWRITEBYTECODE": "1"})
        if proc.returncode or proc.stdout != (stage/"qa/reproduction.log").read_bytes():
            print(proc.stdout.decode("utf-8", "replace"))
            raise SystemExit("FAIL  Isolated replay or transcript comparison")
        subprocess.run(PY+["qa/manifest.py"], cwd=stage, check=True)
    print("PASS  No local build products were copied. The isolated transcript agrees byte for byte.")
    print("Scope  The installed toolchains and prebuilt third-party Lean packages are shared.")


if __name__ == "__main__":
    main()
