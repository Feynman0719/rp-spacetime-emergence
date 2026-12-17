# Part VI · Lean 4 proof map

[Audit output](AxiomAudit.log) · [All declarations checked](AxiomAudit.lean) · [Build and audit driver](audit.py) · [Paper index](../PROOF_INDEX.md)

The project is separate from the upstream formalization. No declaration from the AZ, GL or LMR interfaces is treated as proved here. The source statements include their assumptions as arguments or structures.

## Kernel-checked scope

| Module | Results | Link to the paper | What the proof actually covers |
|---|---:|---|---|
| [Exterior](LocalVI/Exterior.lean) | 11 | 3.2–3.3 | For a unital star subalgebra of bounded operators on any complex Hilbert space, the closed orbit and its orthogonal complement are invariant. The missing projection commutes with the algebra, is contractive and kills the vacuum. `response_exact` gives the greatest lower bound of low-vacuum-probability response bounds. `joint_iff` treats approximation by a family. |
| [Penalty](LocalVI/Penalty.lean) | 5 | 3.2 | Completes the square, bounds the penalty error for a chosen preparer and proves `penalized_exact` for an arbitrary vector. No compactness assumption is required. |
| [Preparation](LocalVI/Preparation.lean) | 8 | 3.2–3.3 | A countable list of unit vectors with strictly positive weights summing to one. Tail control gives a uniform penalty, `mixture_exact` gives the exact greatest lower bound, and `cyclicity_iff` uses totality of the complex span. |
| [Joint](LocalVI/Joint.lean) | 4 | 3.2–3.3 | For increasing star algebras, `joined` is the algebraic union. `diagonal_eventual` and `diagonal_lower` prove both estimates, while `joint_cyclicity_iff` gives the equivalence with integer penalty tending to infinity along the same index. |
| [Parity](LocalVI/Parity.lean) | 3 | 2.5 | `sector_elimination` proves the two-step induction given separation by annihilation tests. `odd_line` and `collapse` prove the star-algebra argument conditional on no invariant odd line. Almost-everywhere phase separation and absence of momentum atoms are analytic inputs in the paper. |
| [Slices](LocalVI/Slices.lean) | 2 | 2.1, 2.6 | Families of matrix entries over arbitrary index sets. If all hidden slices in the intersection are scalar, `tensor_collapse` gives the exact visible form and `vacuum_column` its hidden vacuum support. Normal slice maps for spatial products belong to the paper argument. |
| [Shell](LocalVI/Shell.lean) | 3 | 6.5 | A nonzero finite complex idempotent has squared Frobenius norm at least one. Orthonormal packets give the squared coefficient identity. `finite_probe` forces zero below the strict threshold after division by the number of copies. The scattering and representation hypotheses are not encoded. |
| [Displacements](LocalVI/Displacements.lean) | 4 | 8.1 | A group element commuting with every conjugate has fixed translation difference under the covariance and injectivity hypotheses. Lorentz isometry forces trivial linear part. `modular_word_filter` specializes to time times a real inner product space. |
| [Counting](LocalVI/Counting.lean) | 5 | 7.4 | Gradient relations with isolated highest pure powers reduce all monomials. Finite evaluation spans all functions and `solution_count` gives the cardinality bound. The perturbation producing critical points remains a paper proof. |
| [Thresholds](LocalVI/Thresholds.lean) | 7 | 7.1, 8.3 | `stable_sign` treats the quadratic remainder. `wedge_witnesses` and `tips_witnesses` prove the exact number of witness strings. `exponent_unique` compares two polynomial envelopes with an explicit integer contradiction. |
| [Heat](LocalVI/Heat.lean) | 9 | 7.3, 10.2, 11.4 | Finite spin sums, helicity and tower polynomials, uniform upper and lower polynomial bounds, a sufficient energy-base inequality, boosted velocity and the negative boost estimate. The infinite heat trace is evaluated analytically. |
| [Nuclear](LocalVI/Nuclear.lean) | 5 | 10.2 | `preparation_bound` proves the orthogonal test inequality for the infimum of countable summable Banach nuclear decompositions when such a decomposition exists. It uses a finite Bessel sum and an absolutely controlled infinite expansion. |
| [StateMetric](LocalVI/StateMetric.lean) | 14 | 7.5 | Closed subsets of a unit ball containing its center, on an arbitrary metric space with a specified dense probe list. Infinite weighted metric, separation, triangle inequality, chain increment, cover diameter and `integer_readout`. Analytic strip estimates and the Hausdorff bounds themselves remain in the paper. |
| [Modes](LocalVI/Modes.lean) | 5 | 10.1, 11.9 | `skew_isotropic` proves the half-dimension estimate for any alternating real bilinear form, with no nondegeneracy. `after_moments` combines this with rank-nullity for at most $2q$ constraints on $4q$ cells. `angular_count` and `compression` prove the mode count and complex-span energy bound. |
| [Concentration](LocalVI/Concentration.lean) | 6 | 5.11, 10.3 | Finite spectral sums for singular vectors, half-mass concentration at low frequency, a count from the row budget and the order-three coherent margin. The continuum spectral estimate, determinants and implementer are analytic arguments. |
| [Blocks](LocalVI/Blocks.lean) | 4 | 3.8 | The Hilbert quadratic forms of both block tests are equivalent to the operator norm and squared residual bounds. Positivity on a dense list of linear combinations suffices. Within-list equations give commutation on the full Hilbert space. Diagonal extraction and the form representation argument remain in the paper. |
| [Directions](LocalVI/Directions.lean) | 7 | 4.9–4.13 | The four-form alternative, common-edge kernel, rotation determinant in the boost differential, damping inequality and power bounds. No unbounded generator domains, noncompact integrals or Wigner classification are formalized. |
| [Axis](LocalVI/Axis.lean) | 5 | 11.11–11.12 | The harmonic dimension difference, sum over helicities, equality of the two multiplicities at every weight, rotation-level sum and the degree-four example. No conformal net is postulated in the code. |
| [Readings](LocalVI/Readings.lean) | 7 | 7.8–7.11 | Real orthogonal projections on arbitrary Hilbert spaces, order recovery, the nested increment identity, the error of changing probes between two possibly noncommuting intermediate projections, square-root scaling and the finite simplex inequality. The positive-volume selection and the Tomita graph identification remain paper proofs. |
| [Costs](LocalVI/Costs.lean) | 6 | 3.12, 7.12 | The upper excess inequality, a quadratic square completion and its exact minimum for a positive symmetric map with the specified resolvent vector. Orthogonal reduction and the formula for the joint graph minimum are checked on arbitrary real Hilbert spaces. The minimax and operator-density steps are analytic. |
| **Total** | **120** | **20 modules** | The audit driver requires one output row for each named theorem or lemma in the sources. |

## Reading the exterior result

Given `M`, `Ω` and `ξ`, `space M Ω` is the norm closure of the image of the algebra at the vacuum and `missed M Ω` is the complementary orthogonal projection. The Lean condition `exterior M b` means commutation with every member of `M`. In the application one uses $M=B(O)$. Identifying its commutant with the von Neumann join of the exterior wedges is an operator-algebraic step in the paper. The greatest-lower-bound presentation avoids an implicit convention for suprema of empty sets. The diagonal equivalence does not require the positive-energy uniqueness argument of Theorem 3.4, which is specifically for the fixed penalty $t=1$.

## Recompile and audit

Run from the Part VI directory.

```sh
python3 -B lean/audit.py
```

The script reads the compiler version and the Mathlib checkout identity, checks the pinned manifest, compiles all local modules in dependency order with implicit variable creation disabled and warnings as errors, and parses the output of every `#print axioms` command. It fails on missing rows, unrecognized dependencies, forbidden source tokens and extra local modules. The only permitted dependencies are `propext`, `Classical.choice` and `Quot.sound`. The recorded run used all three across the project.

The prepared dependency cache is consumed read-only through `run-lean`. The local compiled objects go under `../.scratch/olean`. The Mathlib commit and the compiler are pinned in [the audit log](AxiomAudit.log). Prebuilt dependency objects are trusted. This is a local compilation and declaration audit, without an independent rebuild of Mathlib or certification of the entire paper.
