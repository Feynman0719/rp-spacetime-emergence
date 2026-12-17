# Part VI · Proof index

[Technical paper](Technical-VI.pdf) · [Short paper](K-VI.pdf) · [Assumptions and source ledger](ASSUMPTIONS.md) · [Lean statement map](lean/PROOF_MAP.md)

The input class, sign conventions, notation and the interface with III and V are on pp. 3–4. The paper uses independent lines of argument. The table distinguishes a direct derivation on stated hypotheses, an external statement, a model calculation using identified external results, and a counterexample. A “direct” row can use basic analysis and the explicitly stated setup. No entry means independent review or a full kernel check of a continuum theorem.

## Main dependencies

- **A1, general criterion.** The commutant join of the exterior wedges is the full commutant of the bounded intersection. Statements 3.2–3.4 separate missing norm, nontriviality and joint cyclicity. Statements 3.5–3.7 specify the input and the error bounds. Statements 3.8–3.11 give a finite matrix hierarchy, a reduction to reference overlaps and a noncommutation of limits. Theorems 3.12–3.13 give a nonlinear test of both nontriviality and exact joint deficit at one fixed preparation cost. No Wigner or scattering theorem enters those identities.
- **A1, representation obstruction.** The restriction and fixed-size orbit argument in 4.3–4.5 uses GL and LMR only where the restricted hypotheses have been checked. The massive obstruction in 2.5 is independent of this spin argument and of ordered scattering.
- **A1, finite families.** Statements 4.8–4.15 distinguish two nonparallel wedges for the massive deformation from the common-edge and three-pair results for the canonical continuous-spin Bose model. The six-wedge localization proof uses the Casimir and real wedge duality. It does not assume the bounded-intersection conclusion of LMR.
- **A1 and A2, interacting comparison.** In two dimensions 5.9 is external. Lemma 5.10 and Theorem 5.11 add an energy estimate using 9.2, 10.2 and 10.3. The proofs of those estimates do not use 5.11. Repetition in 5.12 separates cyclicity from the bounds. Corollary 8.4 gives a dimension comparison.
- **A1, positive threshold.** Statements 6.1–6.5 isolate an additional shell hypothesis. The BLS noncyclicity test in 6.6 is independent of the field-sector proof. Only 6.9 identifies the two wedge constructions in the stated exponential case.
- **A2, intrinsic identification.** The order count in 7.1, the state metric in 7.5 and the finite projection volumes in 7.8 and 7.11 are distinct tests. The last three need only one nonscalar bounded algebra. Statement 7.12 computes the resolvent probes from the same Gram records and identifies their joint limit. The modular wedge count in 8.3 still identifies dimension after complete bounded collapse.
- **A2, energy and modular comparisons.** Section 9 fixes what is being counted. The proof of 10.1 uses the conformal upper bound and character calculation in 11.1–11.4 only in the massless scalar and Maxwell cases. Those calculations do not use 10.1. The time-axis lower bound of 11.9 uses 10.2 and the cell estimates. The forward example reference in 10.7 is illustrative. Statements 11.10–11.12 give an obstruction to dimension identification from even the entire restricted family on one time axis.

## Statement ledger

The page is the page on which the statement starts. The last column gives the numbered groups in [verify.py](verify.py) that test an aspect of the argument, including finite analogues. A dash means no separate numerical test. The groups do not prove these statements. Each TeX link gives the source position in this edition.


### 2. What survives when all local operators disappear

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [2.1](Technical-VI.pdf#page=4) | 4 | The three reverse encodings ([`ce:three`](src/obstructions.tex#L3)) | Counterexample | LMR 9.1–9.2, 2.2 and the normal slice argument. All bounded moments can lose a tensor factor. | 1, 2 |
| [2.2](Technical-VI.pdf#page=4) | 4 | Positive-energy continuation ([`lem:positive`](src/obstructions.tex#L17)) | Direct | Future spectrum, boundary uniqueness in each timelike direction, Fourier uniqueness on a shell. | — |
| [2.3](Technical-VI.pdf#page=5) | 5 | Lechner's field construction ([`in:deform`](src/obstructions.tex#L28)) | External | Lec 3.4 and §§4–5. Fixed field kernels, real tests, common one-particle vectors, full wedge properties. | — |
| [2.4](Technical-VI.pdf#page=5) | 5 | Two different phase products ([`lem:phase`](src/obstructions.tex#L42)) | Direct | One-sided Fourier support, Poisson extension, analytic reflection, nonzero analytic difference on the massive shell. | 3 |
| [2.5](Technical-VI.pdf#page=6) | 6 | Trivial bounded intersections for the massive deformation ([`th:massive`](src/obstructions.tex#L51)) | Direct on model | 2.2–2.4. Common exterior tests remove the centered even part. Translation spectral measure excludes an odd line. | 3, 8 |
| [2.6](Technical-VI.pdf#page=6) | 6 | A second invisible factor without massless particles ([`cor:massivetensor`](src/obstructions.tex#L74)) | Counterexample | 2.5 and the slicing in 2.1. No massless particles are needed to hide a whole factor. | 1 |
| [2.7](Technical-VI.pdf#page=7) | 7 | A fourth-order test in the deformation family ([`prop:four`](src/obstructions.tex#L83)) | Direct on model | 2.2, 2.5, two ordered norm derivatives and the adjoint of the two-particle contraction. Exact within Input 2.3. | 8 |
| [2.8](Technical-VI.pdf#page=7) | 7 | Instability at finite precision ([`th:instability`](src/obstructions.tex#L106)) | Direct on model | 2.3, 2.5 and finite-sector bounds. Functional calculus transfers arbitrary finite free contraction lists up to positive tolerance. | 8 |

### 3. An exact criterion using exterior measurements

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [3.1](Technical-VI.pdf#page=8) | 8 | Exterior response ([`def:resp`](src/exterior.tex#L18)) | Definition | Exterior commutants, one fixed preparation, all positive contractions and a vacuum penalty. | 1 |
| [3.2](Technical-VI.pdf#page=9) | 9 | The missing weight ([`th:missing`](src/exterior.tex#L27)) | Direct | The missing projection supplies the lower witness. Vacuum-vector approximation gives the upper bound and the joint diagonal limit. | 1 |
| [3.3](Technical-VI.pdf#page=9) | 9 | Three thresholds on the same data ([`cor:threshold`](src/exterior.tex#L55)) | Direct | 3.2, separation and faithfulness. Strict comparison with the vacuum-line threshold detects nontriviality. | 1 |
| [3.4](Technical-VI.pdf#page=10) | 10 | Exterior indistinguishability ([`th:blind`](src/exterior.tex#L72)) | Direct | Spectrum and simple vacuum. Half-plane gluing on commuting algebras and compactness of decreasing effect sets give an unpenalized test. | 1 |
| [3.5](Technical-VI.pdf#page=10) | 10 | Exterior polynomials and error control ([`prop:words`](src/exterior.tex#L104)) | Direct | Bounded strong-star density and geometric series. Both tails are quantified, without a finite uniform optimization claim. | 1 |
| [3.6](Technical-VI.pdf#page=11) | 11 | A sharp upper certificate from Gram forms ([`prop:gram`](src/exterior.tex#L121)) | Direct | Predual quotient and positive part at fixed penalty. A second construction gives explicit certificates with a variable penalty. | 1 |
| [3.7](Technical-VI.pdf#page=12) | 12 | Uniform recovery on a fixed compact set ([`cor:compacttest`](src/exterior.tex#L151)) | Direct | 3.4 and trace-class compression by one Hilbert–Schmidt preparation matrix. | — |
| [3.8](Technical-VI.pdf#page=13) | 13 | Finite matrix tests at fixed cost ([`th:twoblocks`](src/records.tex#L11)) | Direct | Finite positive block constraints, diagonal compactness and a bounded form. Separate cyclicity of each exterior list lets within-list equations impose commutation. | 15 |
| [3.9](Technical-VI.pdf#page=13) | 13 | How much cross-wedge data suffice ([`cor:reference`](src/records.tex#L35)) | Direct | 3.8, Parseval with an explicit residual and a unit-cost test. The reference overlap reconstruction can require a limit. | 15 |
| [3.10](Technical-VI.pdf#page=14) | 14 | Removing the budget too early ([`ce:budget`](src/records.tex#L55)) | Counterexample | Two cyclic multiplication algebras conjugated by a shift and a reflection. Finite Gram independence and a scalar joint commutant force different iterated limits. | 15 |
| [3.11](Technical-VI.pdf#page=14) | 14 | How fast the cost must grow in the example ([`prop:costgrowth`](src/records.tex#L66)) | Direct | 3.10, two trigonometric tests, a Taylor remainder and Bessel bounds. The factorial lower bound concerns the indicated polynomial enumeration. | 15 |
| [3.12](Technical-VI.pdf#page=15) | 15 | Exact duality at a fixed cost ([`th:dual`](src/dual.tex#L12)) | Direct | 3.5, the amplified commutant inequality, square completion and a finite separation argument on the weakly compact ball. Both constants in the comparison are sharp. | 19 |
| [3.13](Technical-VI.pdf#page=16) | 16 | A single score for the two requested conditions ([`th:unit`](src/dual.tex#L52)) | Direct | 3.4, 3.8, 3.12 and separation. The column of scalars has slack. On the joint space irreducibility, isometric restriction on finite matrices and unit-ball density yield the exact limit at unit cost. | 19 |

### 4. Excluding continuous spin at the representation level

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [4.1](Technical-VI.pdf#page=17) | 17 | Exact spectral filter ([`prop:spectral`](src/spin.tex#L6)) | Direct using classification | Massless Wigner disintegration as in LMR §4. A Gaussian average on the inducing fibres has support exactly on nonzero radius. | 2 |
| [4.2](Technical-VI.pdf#page=18) | 18 | Longo--Morinelli--Rehren ([`in:lmr`](src/spin.tex#L22)) | External | LMR 8.5(a). A cyclic bounded intersection of standard real wedge spaces rules out the entire infinite-spin type. | — |
| [4.3](Technical-VI.pdf#page=18) | 18 | A modular restriction for real subspaces ([`lem:restriction`](src/spin.tex#L30)) | Direct | Invariant real subspace of a Tomita fixed space, Gaussian graph core and polar decomposition. | — |
| [4.4](Technical-VI.pdf#page=19) | 19 | The restricted net used in III.2b and III.4b ([`prop:restricted`](src/spin.tex#L39)) | Mixed | 2.2, 4.3 and GL on the restricted open-region net. A separate conjugation argument recovers the wedges. | — |
| [4.5](Technical-VI.pdf#page=19) | 19 | Projection obstruction without individual cyclicity ([`th:noIS`](src/spin.tex#L52)) | Mixed | 4.2–4.4. Restrict to the orbit of one size. Boundary uniqueness for boosts and translations gives a cyclic real intersection there. | 2 |
| [4.6](Technical-VI.pdf#page=20) | 20 | When the spectral filter alone is exact ([`cor:fock`](src/spin.tex#L83)) | Mixed | 4.5, LMR 6.1, 8.5 and 9.1. Real direct sums, Fock factorization and cyclic finite-spin summands. | 1, 2 |
| [4.7](Technical-VI.pdf#page=21) | 21 | A sufficient record law ([`prop:gauss`](src/spin.tex#L99)) | Direct | All cross-wedge ordered Gaussian moments and generation. The GNS Gram isometry intertwines the full transports. | — |
| [4.8](Technical-VI.pdf#page=22) | 22 | Two directions already suffice in the massive deformation ([`prop:pairmass`](src/directions.tex#L11)) | Direct on model | 2.4–2.5 with the common exterior and an open semigroup of shifts. A one-dimensional odd part is again impossible. | 3, 16 |
| [4.9](Technical-VI.pdf#page=22) | 22 | An unbounded common edge ([`lem:prism`](src/directions.tex#L25)) | Direct on model | LMR canonical reflections and 2.2. Restrict along a common edge, average real tensor columns over the Lorentz group in three spacetime dimensions, prove the strip identity and density by polynomial approximation. | 16 |
| [4.10](Technical-VI.pdf#page=23) | 23 | Every two-wedge intersection passes ([`cor:twowedge`](src/directions.tex#L68)) | Mixed | 4.9 or a common spacelike cone. The dichotomy follows from the four defining forms, then 9.1 gives the Bose algebra conclusion. | 16 |
| [4.11](Technical-VI.pdf#page=24) | 24 | Continuous-spin Casimir ([`in:pl`](src/directions.tex#L78)) | External | Reh §§1.1–1.2. Positive Pauli–Lubanski square on a continuous-spin irreducible representation. | — |
| [4.12](Technical-VI.pdf#page=24) | 24 | Low-energy weight under paired boost regularity ([`lem:lowspin`](src/directions.tex#L87)) | Direct on model | 4.11, two-sided boost regularity after physical damping, six-parameter smoothing with vanishing moments and a spectral cutoff. No mixed derivative assumption is used. | 16 |
| [4.13](Technical-VI.pdf#page=26) | 26 | Three independent pairs detect continuous spin ([`th:six`](src/directions.tex#L142)) | Direct on model | 4.9, 4.12, 9.1 and the analytic density of the positive symmetrized momentum measure. Minimality is for the opposite pairs in one frame. | 16 |
| [4.14](Technical-VI.pdf#page=26) | 26 | A finite choice of algebras for the V.5c test ([`cor:six`](src/directions.tex#L169)) | Direct on model | 3.2, 4.6 and 4.13. Coordinatewise Fock intersections give the exact missing weight at any fixed radius. | 1, 16 |
| [4.15](Technical-VI.pdf#page=27) | 27 | A sufficient modular condition beyond the free functor ([`cor:band`](src/directions.tex#L187)) | Direct | 4.12–4.13 on compact nonzero radius bands reducing the specified conjugations. This extra commutation condition is separate from 4.5. | 16 |

### 5. Which phase-space conditions can help?

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [5.1](Technical-VI.pdf#page=27) | 27 | Split implications used here ([`in:split`](src/phase.tex#L10)) | External | Few 2.1 and BDL 5.2. Distinct sufficient hypotheses for a type I interpolant, neither a local generation theorem. | — |
| [5.2](Technical-VI.pdf#page=28) | 28 | Local upper bounds can miss an entire factor ([`ce:phase`](src/phase.tex#L14)) | Counterexample | 2.1, 2.5–2.6 and an isometric range embedding. Upper local norms and ordinary split can survive invisibility. | 1, 9 |
| [5.3](Technical-VI.pdf#page=28) | 28 | Transverse weak mixing ([`lem:mix`](src/phase.tex#L23)) | Direct | Separable positive-energy vacuum representation, rotations in two or more spatial dimensions and Fourier decay. | — |
| [5.4](Technical-VI.pdf#page=28) | 28 | Parallel wedge obstruction ([`th:wedgefail`](src/phase.tex#L30)) | Direct | 5.3. Simultaneous edge translations disprove compactness and enforce an impossible product correlation under split. | — |
| [5.5](Technical-VI.pdf#page=29) | 29 | Upper bounds are unnecessary ([`ce:copies`](src/phase.tex#L41)) | Counterexample | Countable identical scalar factors. Orthogonal excitations and unchanged correlations in distant copies. | — |
| [5.6](Technical-VI.pdf#page=29) | 29 | A direct collar estimate ([`prop:collar`](src/phase.tex#L50)) | Direct | A time collar, small-p nuclear decompositions, submean estimate and finite-dimensional lifts. No converse to 5.1 is assumed. | — |
| [5.7](Technical-VI.pdf#page=30) | 30 | A conditional positive route ([`prop:weakadd`](src/phase.tex#L75)) | Conditional | 2.2 in independent translation differences. The translated subnet has to generate a cyclic space at the stated size. | — |
| [5.8](Technical-VI.pdf#page=30) | 30 | A nonconstant massive scattering function in two dimensions ([`ex:interact`](src/phase.tex#L85)) | External application | The displayed scattering function obeys AL 5.4, 5.3 and 3.4. Only sufficiently large diameters in two dimensions are concluded. | 7 |
| [5.9](Technical-VI.pdf#page=31) | 31 | A finite charge twist ([`in:twist`](src/twist.tex#L5)) | External | BL 4.2 and Tan 4.6, 4.8, 5.1. Order-three subgroup of the inner charge symmetry, both wedge orientations and strict locality in two dimensions. | 13 |
| [5.10](Technical-VI.pdf#page=31) | 31 | Implementing different rotations at the two ends ([`lem:edgeunitary`](src/twist.tex#L16)) | Direct | Smooth spatial generator, finite propagation, time average and CCR on finite vectors. The weighted estimate uses commuting energy and number cutoffs. | 13 |
| [5.11](Technical-VI.pdf#page=33) | 33 | Energy cost of the interacting twist ([`th:twist`](src/twist.tex#L73)) | Mixed | 5.9–5.10, 9.2 for a massive line, 10.2–10.3, 5.1 and 5.6. Nine exterior actions transfer the energy upper bound. The invariant real doublet supplies the lower bound. | 13, 14 |
| [5.12](Technical-VI.pdf#page=34) | 34 | Repeating an interacting species ([`ce:intrepeat`](src/twist.tex#L115)) | Counterexample | 5.5, 5.9. Product slices and finite-subset compression give the exact bounded algebra and product modular operator. | — |

### 6. A single mass shell in a complete scattering theory

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [6.1](Technical-VI.pdf#page=35) | 35 | Ordered wedge scattering ([`in:dd`](src/scattering.tex#L13)) | External | DD 6, 10 and 27 under the indicated wedge assumptions and isolated shell. Onto is additional. | — |
| [6.2](Technical-VI.pdf#page=35) | 35 | Enlarging a fixed radius ([`lem:radius`](src/scattering.tex#L27)) | Direct | The continuation in 4.5, applied to bounded operators with a strictly larger target. | — |
| [6.3](Technical-VI.pdf#page=35) | 35 | Keeping the scattering products inside a subspace ([`lem:packet`](src/scattering.tex#L38)) | Mixed | 6.1 plus norm closure under translations, isolation cutoffs and approximation of strictly ordered packets. | — |
| [6.4](Technical-VI.pdf#page=36) | 36 | Shell generation and the cyclicity radius ([`th:shell`](src/scattering.tex#L47)) | Conditional | 6.1–6.3, surjectivity and the localized argument of 5.7. Shell detection suffices with a strict enlargement in radius. | — |
| [6.5](Technical-VI.pdf#page=36) | 36 | A positive tolerance on the shell ([`cor:oneparticle`](src/scattering.tex#L75)) | Conditional | 3.2, 3.4, 6.4 and Schur multiplicity projections. The strict gap is one divided by the number of copies. | 8 |
| [6.6](Technical-VI.pdf#page=37) | 37 | Complete ordered scattering can miss the entire shell ([`ce:bls`](src/scattering.tex#L101)) | External application | BLS 4.6 and DD 32–33 with 6.4. Complete ordered scattering can be orthogonal to all boundedly prepared one-particle vectors. | 8 |
| [6.7](Technical-VI.pdf#page=38) | 38 | Right spectral convention for the warp ([`in:bls`](src/warping.tex#L5)) | External | BLS §2. Bounded smooth operators, Lorentz-skew matrix and a right spectral integral. | — |
| [6.8](Technical-VI.pdf#page=38) | 38 | Continuity on bounded energy input ([`lem:warp`](src/warping.tex#L16)) | Direct | 6.7, Gaussian cutoffs, compact-energy Fourier inversion and uniform derivative bounds. | 8 |
| [6.9](Technical-VI.pdf#page=39) | 39 | Equality for the massive scalar exponential phase ([`th:warpequal`](src/warping.tex#L48)) | Mixed | 6.7–6.8, 2.3 and duality for both constructions. Successive limits on a common graph core give affiliation and equality only for the exponential phase. | 8 |

### 7. Dimension from the bounded family

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [7.1](Technical-VI.pdf#page=40) | 40 | Bounded inclusion count ([`th:bounded`](src/incidence.tex#L14)) | Direct | 7.2–7.4, two ordered tips and independent null thresholds. Requires arbitrarily small nontrivial diamonds. | 4 |
| [7.2](Technical-VI.pdf#page=41) | 41 | An expectation bound for localized probes ([`lem:boost`](src/incidence.tex#L27)) | Direct | Tomita norm identity, an exponential tangent inequality and the translated boost generator. | — |
| [7.3](Technical-VI.pdf#page=41) | 41 | Order reflection ([`lem:order`](src/incidence.tex#L45)) | Direct | 7.2 with centered, smoothed, rotated and boosted probes strictly within the smaller test region. | — |
| [7.4](Technical-VI.pdf#page=41) | 41 | Sign patterns ([`lem:sign`](src/incidence.tex#L72)) | Direct | Perturb witnesses, locate interior extrema, reduce monomials with the gradient identities and interpolate on a finite set. | 4 |
| [7.5](Technical-VI.pdf#page=43) | 43 | One nontrivial bounded algebra suffices ([`th:metric`](src/metric.tex#L22)) | Direct | The bounded vacuum representation, monotone radii and 7.6–7.7. One nonscalar member suffices. A face argument and simplex parity give the lower Hausdorff bound. | 10 |
| [7.6](Technical-VI.pdf#page=44) | 44 | A strip bound for moving wedges ([`lem:strip`](src/metric.tex#L47)) | Direct | Vary the wedge vertex inside a common analytic coefficient. Both strip edges control the undeformed boost spectral measure. | 10 |
| [7.7](Technical-VI.pdf#page=45) | 45 | A cube from one orbit ([`lem:cube`](src/metric.tex#L72)) | Direct | 7.2, 7.6 and the local powers of relative transformations exclude all nonzero infinitesimal stabilizers in the chosen section. | 10 |
| [7.8](Technical-VI.pdf#page=46) | 46 | An unrounded dimension from the bounded state ([`th:real`](src/responses.tex#L25)) | Direct | 7.9–7.10, the order cone, finite simplex averages, polarization on a pair of nested outside spaces and positive-volume transfer. At least one nonscalar bounded algebra is required for the positive count. | 18 |
| [7.9](Technical-VI.pdf#page=47) | 47 | No common direction of increase ([`lem:signed`](src/responses.tex#L36)) | Direct | 7.2 and 7.6–7.7 on real fixed vectors, rotation averaging and the implication from derivative sign to one-sided inclusion. | — |
| [7.10](Technical-VI.pdf#page=48) | 48 | A common set for small increments ([`lem:good`](src/responses.tex#L54)) | Direct | Monotone increments on disjoint intervals, triple covers for a weak maximal bound and a summable choice of errors. No differentiability in the radius is assumed. | — |
| [7.11](Technical-VI.pdf#page=49) | 49 | Only bounded modular resolvents are needed ([`cor:resolve`](src/responses.tex#L114)) | Direct | 7.8–7.10 on Tomita graphs. Completing both quadratic problems transfers a sign of the resolvent derivative to wedge domain and norm bounds. The resolvents are extended by zero off the corresponding local vacuum spaces. | 18 |
| [7.12](Technical-VI.pdf#page=50) | 50 | Computing the dimension probes from records ([`prop:recordres`](src/responses.tex#L164)) | Direct | 3.8, 3.9, 3.13 and 7.11. A third Gram block evaluates the adjoint column. The global graph minimum is attained on the compressed space by a rank-one contraction for unit targets. | 18, 19 |

### 8. Dimension from wedge measurements

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [8.1](Technical-VI.pdf#page=52) | 52 | Selecting the translations ([`lem:g`](src/wedges.tex#L16)) | Direct | Faithful translations, algebraic generation by modular unitaries and Lorentz rigidity of the fixed displacement. | — |
| [8.2](Technical-VI.pdf#page=52) | 52 | Parallel wedge score ([`prop:score`](src/wedges.tex#L40)) | Direct | 8.1. Strict boundary inclusions, lower semicontinuity and boost scaling give an exact zero-or-one optimized score. | — |
| [8.3](Technical-VI.pdf#page=53) | 53 | Wedge information count ([`th:wcount`](src/wedges.tex#L57)) | Direct | 7.4 and 8.1–8.2. Two affine tests per wedge and independently variable null coordinates give the power d. | 4 |
| [8.4](Technical-VI.pdf#page=53) | 53 | The interacting two-dimensional comparison ([`cor:twoD`](src/wedges.tex#L73)) | Mixed | 5.9, 5.11–5.12, 7.1, 7.5, 7.8, 7.11 and 8.3. Both orientations, a faithful hyperbola and invariant even probes replace the higher-dimensional uses of rotations. | 4, 13 |

### 9. Free models and the choice of local algebra

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [9.1](Technical-VI.pdf#page=54) | 54 | Free second quantization ([`in:free`](src/fields.tex#L5)) | External | LMR 9.1. Real-subspace lattice, twisted CAR formula and second-quantized modular group. | — |
| [9.2](Technical-VI.pdf#page=55) | 55 | Ball identification ([`prop:ball`](src/fields.tex#L18)) | Mixed | 9.1, finite propagation, exterior commutation, spatial contraction of supported Cauchy distributions and mollification. | — |
| [9.3](Technical-VI.pdf#page=55) | 55 | Spinor wedges and balls ([`prop:dirac`](src/fields.tex#L39)) | Direct on free input | 2.2 and 9.1. Cauchy CAR, imaginary rapidity on a graph core, twisted duality and even restriction. | 5 |
| [9.4](Technical-VI.pdf#page=56) | 56 | Even intersections ([`lem:even`](src/fields.tex#L61)) | Direct | 9.3. Faithful even lifts coincide along a chain of overlapping opposite wedges. | — |

### 10. Energy nuclearity and the cost of extra species

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [10.1](Technical-VI.pdf#page=57) | 57 | Energy growth in four dimensions ([`th:heat`](src/thermal.tex#L11)) | Mixed | §9 and 10.2–10.4 with 11.1 and 11.4. Orthogonal cell preparations provide independent lower bounds on the nuclear norm. | 5, 6, 7 |
| [10.2](Technical-VI.pdf#page=58) | 58 | Orthogonal preparations ([`lem:prep`](src/thermal.tex#L22)) | Direct | Bessel on rank-one terms, summable nuclear prices, Jensen and the full or even binomial sum. | 5 |
| [10.3](Technical-VI.pdf#page=59) | 59 | A localized scalar estimate with polynomial damping ([`prop:scalarupper`](src/thermal.tex#L66)) | Mixed | LS 3.2 and 3.3(a), a gap, cutoff factorization, concentration near unit singular values and polynomial damping. Applied in one and three spatial dimensions. | 7, 14 |
| [10.4](Technical-VI.pdf#page=60) | 60 | An explicit spinor estimate ([`prop:carupper`](src/thermal.tex#L111)) | Direct | 9.3–9.4, Fourier row bounds, localized graded derivations and antisymmetric Fock coordinates. | 5 |
| [10.5](Technical-VI.pdf#page=61) | 61 | A thermal matrix algebra ([`prop:finite`](src/thermal.tex#L141)) | Direct | Optimal dual trace witnesses and a finite complex projective second moment give the exact piecewise Banach nuclear norm. | 9 |
| [10.6](Technical-VI.pdf#page=62) | 62 | From a real singular system to a modular map ([`lem:bosereal`](src/bose.tex#L5)) | Direct | 9.1. A real singular system with strictly contractive singular values gives normal coherent-vector coefficients and a summable Fock expansion. | 12 |
| [10.7](Technical-VI.pdf#page=63) | 63 | Scalar towers with a gap ([`prop:massmod`](src/bose.tex#L45)) | Direct on free input | 10.6, a positive gap, a time collar and uniform smooth momentum kernels. LS 3.3(a) and 5.6 give an alternate route. | — |

### 11. A modular trace with a measurable scale

| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |
|---|---|---|---|---|---|
| [11.1](Technical-VI.pdf#page=64) | 64 | Conformal trace formula ([`in:bdl`](src/conformal.tex#L10)) | External | BDL §§3, 5 and 6. Trace formula, singular values and energy upper bound on specified interval pairs. | — |
| [11.2](Technical-VI.pdf#page=65) | 65 | Integer finite helicity ([`in:hel`](src/conformal.tex#L37)) | External | LMPR §§3–5. Each signed helicity starts at the indicated rotation weight with the stated angular multiplicities. | — |
| [11.3](Technical-VI.pdf#page=65) | 65 | From one-particle heat to Fock heat ([`lem:heat`](src/conformal.tex#L41)) | Direct | Nonnegative Fock sum, one-particle Riemann estimate, and dominated convergence in the winding sum. | 6 |
| [11.4](Technical-VI.pdf#page=65) | 65 | Exact modular exponents and coefficients ([`th:char`](src/conformal.tex#L53)) | Mixed | 11.1–11.3 and 9.1. Explicit coefficients for scalar, Maxwell and the paired integer tower. Interval assumptions verified for the tower. | 6 |
| [11.5](Technical-VI.pdf#page=66) | 66 | A correction within two free classes ([`prop:species`](src/conformal.tex#L77)) | Direct on free input | 10.1, 10.3, 11.2–11.4 and spectral atoms. Separate the species exponent in two specified free families. | 7 |
| [11.6](Technical-VI.pdf#page=66) | 66 | Oscillating species counts ([`cor:oscillate`](src/conformal.tex#L103)) | Direct | 11.5 estimates with two slowly shifted cutoffs. Polynomial counting bounds suffice for separate lower and upper limits. | 11 |
| [11.7](Technical-VI.pdf#page=67) | 67 | A split theory without a heat dimension ([`ex:jumps`](src/conformal.tex#L121)) | Counterexample | 11.6, masses growing by increasing powers, and 5.1. Cyclic split systems need not have a heat dimension. | 11 |
| [11.8](Technical-VI.pdf#page=67) | 67 | Time-axis test spaces ([`in:current`](src/currents.tex#L5)) | External | LMPR §4.2, (4.5). Local time-axis current subspaces and angular decomposition. Physical energy is the positive time frequency. | — |
| [11.9](Technical-VI.pdf#page=68) | 68 | Matching energy and modular powers ([`th:currents`](src/currents.tex#L14)) | Mixed | 10.2, 11.1, 11.6 and 11.8. Moment cancellation, isotropic extraction and a uniform energy estimate on the whole complex span. | 12 |
| [11.10](Technical-VI.pdf#page=69) | 69 | Time-axis real systems in four dimensions ([`in:line`](src/line.tex#L13)) | External | LMPR 3.5, §§3.5, 4 and 6, Cor. 4.3. Real interval systems with their positive-energy Möbius action and modular normalization. | — |
| [11.11](Technical-VI.pdf#page=69) | 69 | A scalar in higher even dimension ([`lem:angular`](src/line.tex#L21)) | Direct on free input | 2.2, 4.3, 4.9, 9.1–9.2. Fourier support, moment cancellation of harmonics and spatial derivatives of mollifiers yield real localized components in all indicated even dimensions. | 17 |
| [11.12](Technical-VI.pdf#page=70) | 70 | Indistinguishable time axes in different dimensions ([`th:axisequal`](src/line.tex#L52)) | Mixed | 11.10–11.11, 11.3 and 11.9, 5.1 and §§7–8. Equal real multiplicity spaces give one vacuum and time preserving unitary on all coaxial diamonds. The full families have different dimensions. | 17 |

## Other arguments and numerical scope

- §4.1 uses the bounded Gaussian little-group average. The discussion after 4.6 shows that the two-particle space in the pure continuous-spin example is invisible despite timelike total momentum almost everywhere.
- §5.2 explains how to pass from an intermediate standard bounded outer region to a wedge. §9.3 gives the separate Maxwell argument using double-cone duality and a wedge cover of the exterior.
- §12 compares models, checks the finite examples, plots trace growth, records truncation bounds and separates the indicator-projection calibration from the relativistic argument. The tables and exact output of the checks are in [data/](data/) and [verification.log](verification.log).
- The finite phase grid retains repeated-momentum vectors. This is explicitly different from the almost-everywhere conclusion in 2.4. The bit strings are witnesses for lower bounds. Heat-tail inequalities control the truncations, not the rounding error of every floating-point operation.
- The protection inventory is a separate filesystem observation. See [audit/report.md](audit/report.md) for its scope and discrepancies.
