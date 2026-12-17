#!/usr/bin/env python3
"""Compile the pinned Lean sources, then audit every named local theorem."""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import sys

BASE = Path(__file__).resolve().parent
MODULES = "Stabilizer Corners Vacuum UnitPhase Gauge Predictor Perturbation Commutators Marks Transfer Response Averages Chronology Frequencies Packing Binary Axial Seed Window Gram Depth Hierarchy Reference LongWait Spectral ClockTest Blind PathGap Radial Axes Widths Masks Geometry Central Boost Locality Rest Warp".split()
PIN = "fc4f59e577feb1a4956671bc04ac18aaaf8cd842"
TOOLCHAIN = "leanprover/lean4:v4.36.0"
COMPILER = "611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def require(ok, message):
    if not ok:
        raise SystemExit("FAIL  " + message)


def contents():
    require({f.stem for f in (BASE/"LetterVI").glob("*.lean")} == set(MODULES),
            "module set disagrees with the build order")
    names = []
    for m in MODULES:
        source = (BASE/"LetterVI"/(m+".lean")).read_text()
        require(re.findall(r"^namespace\s+(\S+)", source, re.M) == ["LetterVI."+m],
                f"unexpected namespace in {m}")
        found = re.findall(r"^(?:theorem|lemma)\s+(\S+)", source, re.M)
        require(len(found) > 0, "no named local theorems in "+m)
        names.extend("LetterVI."+m+"."+x for x in found)
    require(len(set(names)) == len(names), "duplicate declarations")
    imports = "".join(f"import LetterVI.{m}\n" for m in MODULES)
    audit = ("import LetterVI\n\n/-! Print the axiomatic dependencies of every local theorem. -/\n" +
             "".join(f"#print axioms {n}\n" for n in names))
    return names, {"LetterVI.lean":imports, "AxiomAudit.lean":audit}


def invoke(*options):
    cmd = [str(BASE/"run-lean"), *options]
    cp = subprocess.run(cmd, cwd=BASE, stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT, text=True, check=False)
    if cp.returncode != 0:
        print(cp.stdout, end="")
        raise SystemExit(cp.returncode)
    return cp.stdout.strip()


def audit_output(output, names):
    pending = output.replace("\n", " ")
    checked = []
    used = set()
    result = re.compile(r"\s*'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)")
    while pending.strip():
        match = result.match(pending)
        require(match is not None, "unrecognized report near "+repr(pending[:180]))
        name, raw = match.groups()
        axioms = {x.strip() for x in (raw or "").split(",") if x.strip()}
        require(axioms <= ALLOWED, f"unapproved dependency in {name} {axioms-ALLOWED}")
        used |= axioms
        checked.append(name)
        pending = pending[match.end():]
    require(checked == names, "a theorem is absent, duplicated or out of order in the audit")
    return used


def main():
    names, expected = contents()
    if sys.argv[1:] == ["--generate"]:
        for name, text in expected.items():
            (BASE/name).write_text(text)
        return
    require(not sys.argv[1:], "expected no arguments or --generate")
    for name, text in expected.items():
        require((BASE/name).read_text() == text, "run audit.py --generate after a declaration change")
    require((BASE/"lean-toolchain").read_text().strip() == TOOLCHAIN, "wrong toolchain file")
    lock = json.loads((BASE/"lake-manifest.json").read_text())
    require([p["rev"] for p in lock["packages"] if p["name"] == "mathlib"] == [PIN],
            "incorrect Mathlib lock")
    pack = BASE / os.environ.get("VIB_PACKAGES", "../../lean-I-V/.lake/packages")
    if not pack.is_dir():
        pack = BASE/".lake/packages"
    repo = pack/"mathlib"
    git = repo/".git"
    head = (git/"HEAD").read_text().strip()
    if head.startswith("ref: "):
        ref = head[5:]
        if (git/ref).is_file():
            head = (git/ref).read_text().strip()
        else:
            matches = [line.split()[0] for line in (git/"packed-refs").read_text().splitlines()
                       if line.endswith(" "+ref)]
            require(len(matches) == 1, "could not identify the Mathlib commit")
            head = matches[0]
    require(head == PIN, "Mathlib checkout disagrees with the lock")
    require((repo/"lean-toolchain").read_text().strip() == TOOLCHAIN, "Mathlib toolchain mismatch")
    ver = invoke("--version")
    require(COMPILER in ver and "version 4.36.0," in ver, "unexpected Lean release")
    print("Part VI B | Lean kernel compilation and declaration audit")
    print(ver)
    print("Mathlib checkout HEAD and manifest", head)
    print("Checking the distributed local sources. Dependency object files are trusted.")
    paths = [Path("LetterVI")/(m+".lean") for m in MODULES] + [Path("LetterVI.lean")]
    require(set((BASE).glob("*.lean")) == {BASE/name for name in expected}, "extra Lean source")
    ban = re.compile(r"\b(sorry|admit|axiom|axioms|unsafe|native_decide|sorryAx|implemented_by)\b")
    for f in [*paths, Path("AxiomAudit.lean")]:
        s = (BASE/f).read_text()
        require(not ban.search(s.replace("#print axioms ", "")), "disallowed source token in "+str(f))
    for f in paths:
        digest = hashlib.sha256((BASE/f).read_bytes()).hexdigest()
        output = invoke("-o", str(Path("../.scratch/olean")/f.with_suffix(".olean")), str(f))
        require(not output, f"unexpected compiler output for {f} {output}")
        print("COMPILED", str(f), digest, flush=True)
    print("Lean options  autoImplicit=false  warningAsError=true")
    print("Audit of every named theorem and lemma in LetterVI")
    output = invoke("AxiomAudit.lean")
    print(output)
    used = audit_output(output, names)
    print("PASS ", len(names), "theorems in", len(MODULES), "modules")
    print("Observed dependencies ", ", ".join(sorted(used)))
    print("Scope  Lean statements and their explicit hypotheses only.")


if __name__ == "__main__":
    main()
