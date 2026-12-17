#!/usr/bin/env python3
"""Generate a human map from the exact set of audited declarations."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
L = ROOT/"lean"

NOTES = """Stabilizer|2.1, 4.7, 11.3|Equivariant selection on a transitive class, impossibility of a single decoder on indistinguishable pairs, and a decoder on the range of any orbit-separating datum.
Corners|2.2|Character averaging in an arbitrary complex algebra and membership of the resulting corner in an invariant submodule.
Vacuum|2.2|For bounded operators on a complex Hilbert space, the phase and adjoint identities, commutation with a preserving operator, and collapse of separating subspaces.
UnitPhase|2.2|An explicit primitive cube root and the phase obstruction for a separating star subalgebra of bounded operators. The rank-one formula, self-adjointness and vacuum normalization of the projection are hypotheses.
Gauge|2.1–2.4, 4.5|The ground and excited summands of a concrete Hilbert model, its sign change, covariance and the action of a map fixed on all columns.
Predictor|3.1, 3.4|Real Hilbert-space projection norms, exact squared errors, monotonicity, sensitivity to a vector and the sandwich bound.
Perturbation|3.3, 3.6, 4.9|Two- and three-factor norm differences, a telescoping bound on finite products of contractions and the scalar gap estimates after the spectral argument.
Commutators|2.3, 6.4, 10.6|Norm witnesses from commutators, passage to a limiting lower bound and stability of strictly nonzero tests.
Marks|2.9–2.11, 3.5|Invariance under relative phases forces a cyclic separating algebra to see the whole marked subspace on an arbitrary Hilbert space. Commutation on total columns, a preparation column, weighted prefix cancellation, strong convergence of conjugates, transfer of commutator witnesses, discontinuity, the half-distance lower bound and a shifted spectral threshold.
Transfer|3.5|Dyadic widths, repeated factors, conversion to exponential decay and numerical inequalities used after the spectral block estimate.
Response|3.3, 4.1, 4.5, 4.8|Invisible perturbations of a column, a nonvanishing commutator, response expansion and reconstruction of left and right multiplications.
Averages|4.3–4.4|Finite sums over spectral cells, cancellation of diagonal terms and the norm estimate after identifying the averaged commutator.
Chronology|4.11|Antisymmetry, cyclic cancellation, invisibility in an earliest chamber, the linear inverse in a Fourier sector and sign constraints.
Frequencies|4.3, 4.12|Sorting positive spectral terms, the degenerate diagonal, finite matrix reconstruction from two waiting variables and elementary bounds.
Packing|4.13–4.14|Isolation, reading and perturbation of a single addressed block, given links and the relevant projection identities.
Binary|4.15–4.17|Self-adjoint and involutive block matrices from commuting square roots, recovery of a graph link and of stored parts, and scalar bandwidth and address bounds.
Axial|3.10–3.13|Two-projection relations, the exact graph projection in a star ring, polar reading, cancellation and inversion of the two nonzero characters.
Seed|3.14, 3.18|Spectral polynomial recovery in a ternary letter, binary reading, a corner isometry, and recovery of all matrix slots from nonzero cross coefficients and the given linear relations.
Window|3.15–3.17|Projection dilation and compression, two block moments, fixed-probability adjustment by continuity, a vacuum norm bound, promotion of a vacuum limit to strong convergence, strong squares and the variance decoder under the indicated limits. Reflection words on Hilbert vectors and the polynomial cost bound against an orthogonal witness.
Gram|4.1, 4.9, 4.17|For arbitrary complete complex Hilbert spaces, construction of a surjective linear isometry from two total families with equal Gram data. Equality on dense matrix elements and intertwining.
Depth|4.17|Actual list words, self-adjoint reversal, blindness through twice the depth, and a unitary intertwining both alphabets from the length bound and density. Agreement of shifts requires their action on the columns.
Hierarchy|4.19–4.21|Adjacent Jacobi exchange and commutator product rule. An induction on lists of weighted Lie blocks converts agreement of block means to agreement of all words up to a slot bound, assuming the spectral separation implication. On Hilbert spaces, inclusion of one more word layer is equivalent to containing all words, with a projection formula for unitary leakage. The quadratic error estimate is proved for arbitrary products in a normed ring with complementary bounded projections and both off-diagonal bounds.
Reference|4.22–4.26|Arbitrary repeated unknown insertions are invisible through twice a given length if they annihilate the earlier reference words. Rank-two probes on complex Hilbert spaces give the two responses and the phase readout. The scalar norm bound, a telescoping cutoff budget and the two high-vector estimate are included. The spectral and chronological parts remain analytic.
LongWait|4.28–4.32|The four-commutator readout on complex Hilbert spaces, both calibrated rows and the action of the last two involutions, finite-pulse cancellation, norm budgets and the single-kick projection obstruction. Affine frequency collisions, existence outside a forbidden finite set, the prefix estimate and finite error arithmetic. The time realization, Baire argument and assignment of the full vector family are in the paper.
Spectral|4.33|For arbitrary Hilbert-space word lists, a uniform thinness hypothesis after at most k controls bounds every moment discrepancy with repeated unknowns through length 2k+2. Includes the projection identity and the finite-pulse polynomial of degree two for an involution. The decomposition of spectral types and the infinite sequence arguments remain analytic.
ClockTest|11.5, 11.8–11.9|The actual two-time norm gap from the irrational rotation of a charge, given the spectral bounds on its multiples. A bounded charge subgroup is trivial. Includes the sign and noise tests, energy shift and logarithm in the embedded eigenvalue, its rank-one equation on a Hilbert space, and spectral rounding. The support addition argument and free-field cores are in the paper.
Blind|11.4|An arbitrary isometry preserving the vacuum transports all time labels under the stated commutation law. Induction on actual word lists proves exact agreement of every ordered moment. A proper closed containing subspace rules out totality.
PathGap|4.18|A finite weighted path quadratic form, its positive cosine profile, the exact lower bound and scalar passage to the norm gap after the Hilbert-space estimates.
Radial|9.7–9.10|Coefficient ratio, its injectivity and inverse, the directional deficit and the finite two-sample error bounds, assuming the Taylor errors.
Axes|5.1–5.5|A multiplicity identity, the singular-value ratio, its flat locus, the central example, opposite waits and separation by spread.
Widths|6.1–6.3|Ball inclusions, midpoint subtraction, extremal differences, half-range reconstruction and error propagation for distances and squared distances.
Masks|6.1, 6.4, 9.3|A third-channel implication with a witness for failure, mixed coefficients, the exceptional-value bound and finite threshold and analytic discard logic.
Geometry|6.2, 8.1–8.2|Real Hilbert-space normal decomposition, orthogonality and lengths, and the Gram reconstruction identity.
Central|7.5–7.8|Central discrepancy, sign reversal and halving, commutation of residual products, the clock correction and elimination of affine drift.
Boost|7.8, 8.1–8.2, 9.2|Scalar two-tilt formulas, boost inversion, scaling of light directions, radius comparison and the signed-velocity bounds.
Locality|8.1, 8.3–8.4, 11.2|Span inclusions, totality and obstruction by a proper subspace, saturation and the two implications for finite reach, conditional on the stated estimates.
Rest|8.7–8.11|Displaced boost inequalities, propagation along a connected path from a local word chart, the actual hyperbolic subdivision limit, right-continuous radius passage and both timelike bounds on the tilted box for an arbitrary real normed transverse space. Constructing the flow chart and proving the common holomorphic strip require the paper.
Warp|10.2, 10.8–10.9|Transport of equal columns, mixed pairings, antisymmetry, sine and charge phases, parity of words, vanishing double commutators in expectation, third-order expansion and centrality from the two kernel identities."""


def build():
    notes = {}
    for row in NOTES.splitlines():
        name, loc, msg = row.split("|")
        notes[name] = (loc, msg)
    audit = (L/"AxiomAudit.lean").read_text()
    log = (L/"AxiomAudit.log").read_text()
    names = re.findall(r"^#print axioms LetterVI\.(\w+)\.(\w+)$", audit, re.M)
    source = defaultdict(list)
    for module in notes:
        f = L/"LetterVI"/(module+".lean")
        digest = sha256(f.read_bytes()).hexdigest()
        if f"COMPILED LetterVI/{f.name} {digest}" not in log:
            raise ValueError("Missing source digest in audit log for "+module)
        for line, text in enumerate(f.read_text().splitlines(), 1):
            m = re.match(r"^(?:theorem|lemma)\s+(\w+)", text)
            if m:
                source[module].append((m.group(1),line))
    if names != [(m,n) for m,v in source.items() for n,_ in v]:
        raise ValueError("Mismatch between sources, map and audit")
    if f"PASS  {len(names)} theorems in {len(notes)} modules" not in log:
        raise ValueError("Missing audit summary")
    checks = re.findall(r"'LetterVI\.(\w+)\.(\w+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)",log)
    if names != [(m,n) for m,n,_ in checks]:
        raise ValueError("Audit report mismatch")
    deps = Counter(x.strip() for _,_,raw in checks if raw for x in raw.split(","))
    if set(deps) != {"propext","Classical.choice","Quot.sound"}:
        raise ValueError("Unexpected axiom footprint")
    lines = [
        "# Lean proof map for Part VI B", "",
        f"All {len(names)} named local theorems and lemmas in {len(notes)} modules were rebuilt and queried individually. The map uses the order in [LetterVI.lean](LetterVI.lean). Statement numbers refer to the [technical paper](../Technical-VI-B.pdf) and [proof index](../PROOF_INDEX.md). Each row identifies the portion actually formalized.", "",
        "## Audit and trust boundary", "",
        "- Lean 4.36.0, compiler `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`. Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. See the [toolchain](lean-toolchain), [Lake package](lakefile.toml) and [lock](lake-manifest.json).",
        "- [run-lean](run-lean) passes `-DautoImplicit=false -DwarningAsError=true` on every invocation. [audit.py](audit.py) checks the pin and tool versions, recompiles local sources, checks the generated declaration inventory, rejects forbidden proof shortcuts and parses every result from [AxiomAudit.lean](AxiomAudit.lean). The [audit log](AxiomAudit.log) includes the compiled source digests.",
        "- Counts of declarations mentioning each axiom, with possible overlap, are "+", ".join(f"`{x}` ({deps[x]})" for x in sorted(deps))+". No other axioms occur in the reports. The local sources have no `sorry`, `admit` or user axiom.",
        "- The Lean kernel, compiler, library and prebuilt dependency objects are trusted. The check compares Mathlib HEAD to the pinned revision. It does not rebuild Mathlib or hash every file of the dependency checkout.",
        "- No postulate stands for a companion result or literature theorem. Spectral disintegration, modular theory, Fourier boundary values, Baire arguments, generation in type III, the field models and the global reconstruction remain paper arguments. A conclusion involving an analytic bound can use that bound as an explicit local hypothesis.",
        "", "## Replay", "",
        "From the release root use `python3 -B lean/audit.py`. The default read-only package location is `../lean-I-V/.lake/packages` relative to the release root. A built copy of the same packages can be specified with an absolute `VIB_PACKAGES` path. If the default is unavailable, the launcher also accepts `lean/.lake/packages`. Only the local modules are built under `.scratch/olean`. The optional `--generate` rewrites the two local driver sources after development changes. Ordinary validation uses no generation flag.",
        "", "## Modules", "",
        "| Module | Statements | Count | Verified content |","|---|---|---:|---|"
    ]
    for m,(loc,msg) in notes.items():
        lines.append(f"| [{m}](LetterVI/{m}.lean) | {loc} | {len(source[m])} | {msg} |")
    lines += ["","## Declaration locations","","Each listed name has prefix `LetterVI.Module.` with the indicated module name. Links open the declaration line in the local source.",""]
    for m,decls in source.items():
        lines.append(f"**{m}**  "+", ".join(f"[`{n}`](LetterVI/{m}.lean#L{line})" for n,line in decls))
        lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    content = build()
    out = L/"PROOF_MAP.md"
    if sys.argv[1:] == ["--write"]:
        out.write_text(content)
    elif sys.argv[1:]:
        raise SystemExit("Use no flags to compare, or --write to regenerate.")
    if out.read_text() != content:
        raise SystemExit("FAIL  Lean proof map is out of date")
    print("PASS  Every declaration in the Lean map has a matching source location and audited name.")
