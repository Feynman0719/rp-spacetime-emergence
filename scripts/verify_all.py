"""Audit each release module in a new process, including missing or broken modules."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
MODULES = (
    "01-foundations-free-fields/01-vacuum-time",
    "01-foundations-free-fields/02-multi-vacuum",
    "01-foundations-free-fields/03-fermion-time",
    "01-foundations-free-fields/04-vector-time",
    "01-foundations-free-fields/05-scalar-5A",
    "01-foundations-free-fields/06-scalar-5B",
    "02-two-point-covariance/01-euclidean-6",
    "02-two-point-covariance/02-6C-final",
    "02-two-point-covariance/03-affine-final",
    "03-stability-and-rg/01-rp-stability-final",
    "03-stability-and-rg/02-spin-stability-final",
    "03-stability-and-rg/03-kl-stability",
    "03-stability-and-rg/04-yukawa-rg",
    "03-stability-and-rg/05-qed-rg",
    "03-stability-and-rg/06-multi-threshold-rg",
    "04-interacting-higher-point/01-6C-N3",
    "04-interacting-higher-point/02-6C-N4",
    "06-spin-statistics",
)


def verify_manifest(folder):
    name = "SHA256SUMS" if (folder / "SHA256SUMS").is_file() else "MANIFEST.sha256"
    entries = (folder / name).read_text(encoding="utf-8").splitlines()
    if not entries:
        raise ValueError(f"Empty {name}")
    for line in entries:
        digest, path = line.split("  ", 1)
        with (folder / path).open("rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != digest:
                raise ValueError(f"SHA-256 mismatch in {path}")


def main():
    env = os.environ.copy()
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
        env[variable] = "1"
    failed = []
    for module in MODULES:
        folder = ROOT / module
        start = perf_counter()
        print(f"\n--- {module} ---", flush=True)
        try:
            result = subprocess.run([sys.executable, "-I", "-B", "verify.py"], cwd=folder, env=env)
            verify_manifest(folder)
            passed = result.returncode == 0
        except (OSError, ValueError) as exc:
            print(exc, file=sys.stderr)
            passed = False
        if not passed:
            failed.append(module)
        status = "PASS" if passed else "FAIL"
        print(f"{status} {module} ({perf_counter() - start:.2f}s)", flush=True)
    print(f"\nPASS {len(MODULES) - len(failed)}/{len(MODULES)}   FAIL {len(failed)}")
    for module in failed:
        print("FAIL", module)
    return int(bool(failed))


if __name__ == "__main__":
    sys.exit(main())
