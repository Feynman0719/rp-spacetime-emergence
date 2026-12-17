#!/usr/bin/env python3
"""Recompute the mathematics and release documents in place, reading the saved logs.

Only build products below .scratch/ are written. Neither protection scanner runs.
A successful offline replay certifies the recorded differences, not preservation.
"""
from hashlib import sha256
from pathlib import Path
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PY = [sys.executable, "-B"]


def require(flag, message):
    if not flag:
        raise SystemExit("FAIL  "+message)


def run(description, cmd, saved=None, **env):
    print("\n"+description, flush=True)
    proc = subprocess.run(cmd, env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1", **env},
                          cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode or saved is None:
        print(proc.stdout.decode("utf-8", "replace"), end="", flush=True)
    require(proc.returncode==0, description)
    if saved is not None:
        ref = (ROOT/saved).read_bytes()
        if proc.stdout!=ref:
            a = ref.splitlines()
            b = proc.stdout.splitlines()
            i = next((j for j,(s,t) in enumerate(zip(a,b)) if s!=t),min(len(a),len(b)))
            print("First different line, if any",i+1)
            print("Archived",a[i:i+1])
            print("Computed",b[i:i+1])
            raise SystemExit("FAIL  Output differs from "+saved+". Check the environment and the calculations.")
        last = [s.decode() for s in ref.splitlines() if s.startswith(b"PASS ")]
        require(len(last)==1,"missing or repeated status line "+saved)
        print(last[0])
        print("Identical archived log", saved, sha256(ref).hexdigest(), flush=True)


def main():
    require(len(sys.argv)==1,"This script takes no arguments")
    print("Part VI | Local reproduction with the recorded toolchain")
    run("1. Finite calculations and numerical tables", PY+["-Werror","verify.py"], "verification.log")
    run("2. Fresh compilation of each local Lean module and axiom audit",
        PY+["lean/audit.py"], "lean/AxiomAudit.log")
    run("3. TeX build with fixed dates and three passes",["sh","qa/build.sh"],VI_STAGE_ONLY="1")
    for file in ["Technical-VI.pdf","K-VI.pdf"]:
        rebuilt = (ROOT/".scratch/tex"/file).read_bytes()
        require(rebuilt==(ROOT/file).read_bytes(),"different PDF bytes in "+file)
        print("Identical archived PDF",file,sha256(rebuilt).hexdigest())
    run("4. Proof index, pages and source positions", PY+["qa/index.py"])
    run("5. PDF destinations, fonts, text and page margins", PY+["qa/pdf_check.py"])
    run("6. Markdown targets, paper cross-references and numerical inventory", PY+["qa/documentation.py"])
    run("7. Replay of saved filesystem observations only", PY+["audit/report.py"])
    print("\nPASS  Calculation logs, local Lean compilation, PDF rebuilds and release checks agree.")
    print("WARNING  The saved observations include protected-path changes and unavailable names.")
    print("The last step verifies their reporting only. It does not visit the protected paths.")
    print("The full analytical arguments and imported theorems require mathematical review.")


if __name__=="__main__":
    main()
