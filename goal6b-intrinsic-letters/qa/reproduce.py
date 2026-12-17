#!/usr/bin/env python3
"""Recompute the local checks and rebuild both papers with the recorded tools.

Only transient products below .scratch/ are written by the replay. The final
comparison reads the two archived observations without sampling any live paths.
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


def run(description, cmd, saved=None, observation=False, **env):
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
        if observation:
            print(ref.decode(), end="")
        else:
            last = [s.decode() for s in ref.splitlines() if s.startswith(b"PASS ")]
            require(len(last)==1,"missing or repeated status line "+saved)
            print(last[0])
        print("Identical archived log", saved, sha256(ref).hexdigest(), flush=True)


def calculations():
    print("Part VI B | Local reproduction with the recorded toolchain")
    run("1. Finite calculations and numerical tables", PY+["-Werror","verify.py"], "verification.log")
    run("2. Fresh compilation of each local Lean module and axiom audit",
        PY+["lean/audit.py"], "lean/AxiomAudit.log")
    run("3. TeX build with fixed dates and three passes",["sh","qa/build.sh"],VIB_STAGE_ONLY="1")
    for file in ["Technical-VI-B.pdf","K-VI-B.pdf"]:
        rebuilt = (ROOT/".scratch/tex"/file).read_bytes()
        require(rebuilt==(ROOT/file).read_bytes(),"different PDF bytes in "+file)
        print("Identical archived PDF",file,sha256(rebuilt).hexdigest())
    run("4. Lean proof map and audited declarations", PY+["qa/lean_map.py"])
    run("5. Proof index, pages and source positions", PY+["qa/index.py"])
    run("6. PDF destinations, fonts, text and page margins", PY+["qa/pdf_check.py"], "qa/pdf_check.log")
    run("7. Markdown targets, paper cross-references and numerical inventory", PY+["qa/documentation.py"])


def main():
    require(len(sys.argv)==1,"This script takes no arguments")
    calculations()
    run("8. Comparison of saved filesystem observations only", PY+["audit/observe.py"],
        "audit/comparison.log", observation=True)
    print("\nPASS  Calculation logs, local Lean compilation, PDF rebuilds and release checks agree.")
    print("Step 8 verifies the report on the named observations only.")
    print("Full analytical arguments and imported inputs require separate mathematical review.")


if __name__=="__main__":
    main()
