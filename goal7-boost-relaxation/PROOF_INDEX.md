# Part VII · Proof index

[Technical report](Technical-VII.pdf) · [Brief](K-VII.pdf) · [VI A source audit](DEPENDENCIES.md) · [Premises and external results](ASSUMPTIONS.md) · [Lean coverage](lean/PROOF_MAP.md)

The source audit and the replacement arguments are separate. A source-level use of A does not prove logical necessity of A. The fourth level 0 means that no modular boost assumption is consumed in the indicated step. The three stronger levels are the exact operator equation A, geometric modular-unitary action B and Borchers translation action C. All comparisons retain the independent hypotheses.

## Calibration, examples and dimension

| Claim | Proof location | Result, method and dependency |
|---|---|---|
| Conventions and affine speed | [§1](src/regimes.tex#L1) | C and translation faithfulness fix the linear part. Axial symmetries remove a common affine offset in 4D. The source-only table has 96 rows. |
| 2.1 | [Residual law](src/residual.tex#L3) | Quotient commutes with translations. Standard-pair functoriality makes it a group, and complement duality reverses it. See [residual](data/residual.csv). |
| 2.2 | [4D lift](src/residual.tex#L22) | Central group of pairs, BGL lifting, cancellation on the boost planes and a flip. Commuting internal quotient classifies all supplied choices. |
| 2.3 | [Rigidity](src/residual.tex#L45) | Lorentz shears and disjoint spectral bands force norm two for every nonidentity boost in a nontrivial internal representation. [Shears](data/shears.csv) and [shift](data/shift.csv) test the formulas. The tail example is [here](src/models.tex#L43). |
| Clock comparison | [End of §2](src/residual.tex#L60) | The signs for the laboratory clock of VI B differ from the signs for two competing boosts. Rank one admits an abelian internal correction. |
| 3.1 | [Wrong supplied spin](src/models.tex#L3) | LMR §7 mechanism. Hyperboloid coordinates exhibit the nonzero little-group spectrum. The central example uses the covering group. |
| 3.2 | [Fixed radius](src/models.tex#L18) | On the inducing spaces, independent scale changes of the internal little translations contradict bounded total radius. A separate C route assumes fixed-space membership and two-sided paired boost domains. It imports the VI A smoothing estimate. |
| 3.3 | [Local equivalence](src/models.tex#L32) | Apply VI A 4.5 to the canonical lift. On the locally visible null sheet, exclusion for the supplied representation is equivalent to triviality of the internal action there. |
| 3.4 | [Failure of VI A 8.1 at C](src/models.tex#L47) | An oriented transverse multiplier changes the real Tomita spaces. A modular commutator is a multiplier commuting with all conjugates. Averaging its phase precludes any translation action. The following paragraph proves the selector at B. |
| 3.5 | [Finite shell multiplicity](src/models.tex#L70) | A scalar plus a transverse massive vector supplies an odd covariant fibre map. Its one-particle error can be arbitrarily small. [Shell samples](data/shell.csv) cover both constructions. The end of §3 constructs pairwise commuting residuals at C which violate B. |
| VI A 7.2 | [Sign counterexample](src/geometry.tex#L2) | Smooth real multiplicity modes acquire unbounded signed cross terms with fixed geometric expectation. |
| 4.1 | [Paired means](src/geometry.tex#L9) | Compare regularized derivatives before invoking a first moment. The two exponentially controlled tails prevent cancellation. [Gaussian checks](data/moments.csv). |
| 4.2 | [Moving wedges](src/geometry.tex#L43) | Move compactly supported momentum coefficients using only C. Opposite strips imply modular invariance and then vacuum support. |
| 4.3 | [Dimension transfer](src/geometry.tex#L56) | Substitutes 4.1–4.2 into the sign and orbit steps of VI A §7. The remaining counting and covering proofs are imported. [Radius clause](src/geometry.tex#L65) uses B in 4D. |

## Information, costs and records

| Claim | Proof location | Dependency and check |
|---|---|---|
| 5.1 | [Six-wedge intersection](src/tests.tex#L9) | Cauchy support outside a cube, VI A 4.8 and 4.13, and normal slices. [Axis ranks](data/axes.csv), [kinematics](data/kinematics.csv). |
| 5.2 | [Vacuum failure](src/tests.tex#L19) | Exact conditional independence of all measured pairs forces scalar intersection by separation. |
| 5.3 | [Preparation recovery](src/tests.tex#L26) | Jensen gap with erasure, common binary part and spectral uniqueness on the invariant join. [Recovery table](data/recovery.csv). |
| 5.4 | [Nuclear comparison](src/tests.tex#L47) | LS for free scalar nested balls, graph comparison, restriction and isometric embedding. Dense filtered range uses reducing projections in the three negative examples. [Conditional verdicts](data/models.csv). |
| 6.1 | [Cost bounds](src/cost.tex#L8) | Basis optimization, measured Hellinger upper bound and scalar logarithm inequality. [Entropy comparisons](data/entropy.csv). |
| 6.2 | [Matrix index](src/cost.tex#L22) | Matrix units attain the dual trace bound. Fixed-index examples disprove general identification. [Reverse failure](data/reverse.csv). |
| Matrix example | [Two qubits](src/cost.tex#L38) | Exact tangent certificate and independent feasible column. [Values](data/qubits.csv). |
| 7.1 | [Two responses](src/access.tex#L7) | VI B 4.1 on the compressed laboratory. All complement shifts preserve the full word-cyclic space. Spectral endpoints exclude equivalence. |
| 7.2 | [Three levels](src/access.tex#L16) | Identical lower moments, unequal fifth moment. [Finite words](data/access.csv). |
| 7.3 | [Access test](src/access.tex#L24) | Word quotient, insertions and comparison with independently total references. Uses VI B 4.19 only for response conversion. |
| 7.4 | [Ambient obstruction](src/access.tex#L34) | Spectral-theorem classification of time-commuting isometries. The finite rectangular check tests cancellation only. |
| Boundaries | [§8](src/limits.tex#L1) | Limits of the extension and of the finite checks. |

## Questions left open

* The C counterexample invalidates the translation selector of VI A 8.1. It does not calculate every possible C-only wedge counting exponent or rule out other selectors.
* The sixfold band substitute is sufficient. Conjugation commutation alone at C is not established as a substitute. A C-only fixed-size continuation theorem is not claimed.
* The loss calculation pertains to specified measured erasure channels. It provides no general decision for quantum conditional expectations or recovery on other regions.
* Uniform small errors in the GMA action itself have no specified metric in the question. The operator-norm dichotomy assumes exact B. Strong tests and one-particle tests have separate counterexamples.
