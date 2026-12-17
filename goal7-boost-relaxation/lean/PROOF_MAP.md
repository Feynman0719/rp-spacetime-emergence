# Part VII · Formal scope

Run `python3 -B lean/audit.py` at the release root. [AxiomAudit.log](AxiomAudit.log) records a successful clean compilation of the local source modules, their aggregate and the printed dependencies of all 23 supporting algebraic, group-identity, and scalar inequality lemmas. The toolchain is Lean 4.36.0, Mathlib revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, with `autoImplicit=false` and `warningAsError=true`. The audit rejects proof placeholders, local axiom declarations, unapproved dependencies and missing printed names. Precompiled imported objects are trusted.

| Module | Declarations | Exact scope |
|---|---|---|
| [Residual](BoostVII/Residual.lean#L13) | `equal_actions`, `cocycle`, `direct_law`, `dual`, `transport` | Group identities for two implementations of the same conjugation. The group may be specialized to a unitary group. Commutation of the original families is a premise of the direct law. |
| [Residual](BoostVII/Residual.lean#L46) | `flip_kills`, `product_residual` | Vanishing of the central one-parameter discrepancy and multiplicativity of the quotient under the stated commutations. |
| [Residual](BoostVII/Residual.lean#L65) | `approximate_minus`, `distance_gap` | Norm triangle and limiting numerical step for the gap two in 2.3. The orthogonal band construction is analytic. |
| [Costs](BoostVII/Costs.lean#L10) | `square_completion`, `one_effect`, `sum_effects`, `envelope` | Scalar and finite-sum inequalities for square-root probabilities in 6.1, including the bound by the minimum eigenvalue parameter. The finite sum takes normalized squared coordinates as hypotheses. |
| [Costs](BoostVII/Costs.lean#L22) | `tv_lower`, `markov_lower` | Algebraic consequence of the VI A two-sided bound (`D² ≤ L ≤ 2D − D²`, distinct from the projection proof in `cost.tex` 6.1) and the quadratic identity `v²/2 = (p − m̄)² + (q − m̄)²` in the midpoint argument. No formal claim of entropy concavity. |
| [Costs](BoostVII/Costs.lean#L30) | `plateau`, `half_value`, `gaussian_pair` | Qubit trace and dual objective, exact half-parameter value, and sign step after analytic moment existence. |
| [Access](BoostVII/Access.lean#L9) | `compress_product`, `compress_words` | Cancellation under a left inverse, including induction over words, for 7.4. |
| [Access](BoostVII/Access.lean#L23) | `identical_triples`, `invisible_block`, `compression_defect` | Noncommutative ring identities used in 7.1. A projection and an adjoint left inverse are supplied at application. |

The continuum statements and the external assumptions are hand mathematics. No invocation of the Lean checker is a verification of BGL, LMR, Tomita theory, or the continuum model table. The driver and lock files use the read-only dependency strategy of Part VI B. To refresh the generated imports and audit statements after changing theorem names, run `python3 -B lean/audit.py --generate` in this release only.
