# Lean IV · Parts I–V

This Lake library checks selected mathematical steps of [final-I-V](../final-I-V/PROOF_INDEX.md). The principal entry points are the [proof map](PROOF_MAP.md), the [import root](LeanIV.lean), the [external contracts](LeanIV/Tier3Interfaces.lean) and the [verification receipt](lean-verification.log).

## Reproduce

Use Python 3.11 or later, Git and the Lean toolchain in [lean-toolchain](lean-toolchain). The release pins Lean 4.36.0 at `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9` and Mathlib at `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. All nine dependency revisions are recorded in [lake-manifest.json](lake-manifest.json). The working installation has a project-local copy of the package cache. A clean checkout needs network access for any missing packages and compiled Mathlib artifacts.

```sh
cd /Users/hayun/Desktop/notebook/study/QM/outputs/lean-I-V
python3 -B verify.py
shasum -a 256 -c MANIFEST.sha256
```

The verifier checks the sealed inventory, verifies the protected trees, compares the inherited source with the original, validates all map links to Lean statements, runs `lake build`, reads the actual compiler options in every project trace, checks every locked Git revision and tracked diff, runs the axiom queries, and replays each module containing declarations in a separate Lean kernel process. It checks the inventory and protected trees again before printing `All checks passed.`. It never refreshes the expected hashes. Replay takes longer than an incremental build.

For a stand-alone build or axiom inspection, only the project sources and dependencies are needed. The full provenance check additionally requires the original sibling trees in their recorded state. A later edit to an original intentionally causes that check to fail. The following commands use the pinned toolchain through Elan.

```sh
LEAN_NUM_THREADS=2 lake build
lake env lean -j2 -DwarningAsError=true -DautoImplicit=false qa/AxiomAudit.lean
LEAN_NUM_THREADS=1 lake env leanchecker -v LeanIV.Part3
```

## Coverage

There are **124 explicitly declared theorems**, including all 34 inherited results and 90 new results. The [audit program](qa/AxiomAudit.lean) also queries 32 definitions, 4 abbreviations and 17 structure types. The 177 reports cover source-level declarations, excluding compiler-generated auxiliaries and individual projections. A queried structure type can have no nonstandard dependencies while still having no supplied inhabitant.

| Module | Theorems | Checked content |
|---|---:|---|
| [Common](LeanIV/Common.lean) | 11 | Finite tests, C*-algebra square roots, vector errors, binary optimization, subspace distance, composition, exponential iteration and contact reversal |
| [Part I](LeanIV/Part1.lean) | 10 | Subtractions, odd polynomial elimination, complex charts, angular rigidity, moment and interpolation tails |
| [Part II](LeanIV/Part2.lean) | 23 | Word swaps, complex PSD, weighted series, Coxeter signs, Green jets, a non-strict Bang estimate and Stinespring error arithmetic |
| [Part III](LeanIV/Part3.lean) | 10 | Coordinate boost rank, Lorentz signs, finite word spans, normalized loss, singular block PSD, isometric displacement |
| [Part IV](LeanIV/Part4.lean) | 12 | Signed complete graphs, clipped derivatives and the two orders of limits |
| [Part V](LeanIV/Part5.lean) | 54 | The 34 original statements plus Legendre gaps, averaging estimates and band bounds |
| [Bridge](LeanIV/Bridge.lean) | 4 | Checked NSV witness, divergence for the Green ratios, noisy binary experiment and passage from local duality to the score supremum |
| [Tier 3](LeanIV/Tier3Interfaces.lean) | 0 | Indexed input and conclusion types with no global instances |

The original [FormalCore.lean](../goal5-informational-emergence/FormalCore.lean) body, starting at its first module comment and including all 34 queries, occurs verbatim in Part5. Its imports are public in this library. Additional Part V results use a separate namespace. The new modules can be imported individually. The root contains imports only. The six proof modules do not import the external contracts.

## How to read a theorem

Tier 1 comprises algebraic, finite and exact scalar arguments. Tier 2 uses Mathlib analysis, topology and linear algebra and can have local mathematical premises. All proofs in both tiers are checked against the same allowed set of foundational dependencies, namely `propext`, `Classical.choice` and `Quot.sound`. Hypotheses in a theorem's type are distinct from global axioms. The proof map links to those types.

Tier 3 records typed contracts for external mathematical input. The algebra carriers are sets of bounded operators. Their von Neumann property, spectral and modular semantics, geometry of the cover, representation predicates and free-field construction must be justified for a chosen interpretation. The time convention is `D(r) = Δ^(-ir/(2π))`. The AZ type conclusion requires a proper inclusion and the factor assumption. GL is applied on the specified restricted Hilbert space. LMR refers to intersections of containing wedges. DeJeu encodes the finite-dimensional determinacy and L² consequence on active coordinates. The NSV contract has a checked witness obtained by a finite normalized jet estimate and Grönwall. See the edition's [source comparison](../final-I-V/CITATION_CHECK.md) for the associated literature.

## Boundaries that affect interpretation

* **U.** The proof treats the real self-adjoint space and distances to its submodule directly. Normal predual duality, Jordan decomposition and the identification of physical effects enter the binary reduction as hypotheses. The C*-algebra norm bound applies to positive matrices in their operator norm.
* **I.** The odd-polynomial step starts after the distributional reduction. Complex estimates concern the rational integrand, chart and finite Laurent support. Analytic gluing, reduction to this support and the full moment problem remain external. The nearest-atom estimate is used on the tail.
* **II.** Mixed-side even exchanges and the limiting PSD input must be supplied. For the infinite weighted test the two series are summable by hypothesis. The Green proof differentiates the explicit rational defect at every order. The Coxeter alternative uses the Clifford relation for the odd pair and an exchange sign for parity k. No 384-element enumeration was used. The corner argument uses padded operators with the row convention, so its L is the adjoint of the column in the paper. Existence of the dilation is a separate input.
* **III.** The rank formula assumes normalized boost coordinates spanning the spatial space. The sign check is for that coordinate quadratic form. The finite word result concerns orbit spans. In the entropy estimate `pinskerSmall`, the Araki relative-entropy lower bound $2\varepsilon^2 d^2 \le L$ is taken as a hypothesis (not derived from `Tier3.Pinsker`), and the normalized loss must tend to zero on the chosen filter. A zero lower limit gives the estimate along a suitable sequence. The lower bound alone gives no small-time decay. The complex block criterion assumes only G positive semidefinite and B nonnegative and uses no inverse. The projection estimate takes an isometry fixing the candidate vector.
* **IV.** The ratio result assumes an optimal labeling on a complete graph of at least three vertices. Ordered counts include both orientations and repeated-index contributions vanish. The derivative proof includes the transition to saturation. The limit proof starts with the exact two-mode formula and positive frequencies tending to infinity.
* **V.** Both constants are optimal in the scalar mode inequalities for all relevant degrees. The proof uses rational tables through degree 15 and a decreasing envelope for every higher degree. Passing from the mode inequalities to functions still requires the harmonic decomposition and its realizable equality modes. The circle and energy bounds explicitly take the marginal laws, analytic integral estimates, norm representation and integrated remainder where needed. The physical operator construction is outside those estimates.

## Integrity and replay

[MANIFEST.sha256](MANIFEST.sha256) covers the complete release payload, including the log and the protected-tree inventory. The manifest cannot hash itself. The mutable `.lake` dependency and build directory is excluded. The log contains hashes of the payload preceding the log, avoiding a circular dependency. Protected files are compared using their SHA-256 contents, mode, size and modification time. Directories and symlink targets are also checked without following links. The baseline covers every goal1–goal5 package, claude-review-I-V, final-I-V, pre-claude-audit and QM_github.

An optional aggregate invocation of Lean 4.36.0's `leanchecker LeanIV` exited with signal 11 during development on this host. The verifier selects each of the eight declaration-bearing modules separately in a fresh process. All eight replays are required. Kernel replay checks local declarations against the imported environment. It does not independently reconstruct Mathlib, validate the physical inputs, or certify the complete manuscripts.

