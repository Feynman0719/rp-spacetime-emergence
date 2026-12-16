# Cross-review and release audit · v1.0

16 December 2026 · From Observation Records to Spacetime · Parts I–V

**Decision.** The five parts constitute a conditional reconstruction. A record can generate one oriented motion under spectral and future-separation hypotheses. Four translations require joint information across settings. Transport to wedge algebras and realization by bounded local observables or fields have additional tests. No assertion of minimal axioms, unique spacetime from state positivity, or a nonperturbative interacting realization in four dimensions is made.

**Release scope.** The 69 common and part sections of the predecessor were rewritten in English, with II.2c added to document a concrete derivative estimate. All six technical sources, including III-A and III-B as distinct chapters of Part III, and the Part IV plot input remain byte-identical to the reviewed edition. The [index](PROOF_INDEX.md) distinguishes synthesis entries, technical statements and explicit proof ranges. Main arguments and source comparisons are in English. [A short summary](SUMMARY_KO.md) is in Korean.

## 1. Dependencies and review decisions

| Location in the reading edition | Change or verification | What still has to be supplied |
|---|---|---|
| [U.0](Reading-I-V.pdf#page=2), [U.6](Reading-I-V.pdf#page=10), [V.4](Reading-I-V.pdf#page=68) | G17 already obtains the action on translations. V.4 rewrites that result in the coordinates of III-A, checking rank, sign and the factor of two in the time unit. | V.4 supplies no independent evidence for the dimension. The joint setting data and G17 tests are essential. |
| [U.6](Reading-I-V.pdf#page=10), [IV.4](Reading-I-V.pdf#page=52) | First prove a standard limiting inclusion. Only after applying the HSMI theorem can one introduce its associated physical translation. Compare the group with the original records as in S05. | Modular time $t$ and translation $a$ are distinct parameters. The branch in IV supplies no joint G11 law. |
| [V.5b–c](Reading-I-V.pdf#page=70) | Arbitrary bounded letters can be the unit balls of a given wedge net. The reverse theorem covers the entire stated ordinary wedge class. | On that class the record conditions have no greater discriminatory power than the wedge axioms. The physical content of the forward direction depends on independently specified letters. Bounded-region content can differ. |
| [I.R1](Reading-I-V.pdf#page=13), [I.R6](Reading-I-V.pdf#page=18) | Credit the complex-angle method to Qiu. State and prove an independent lemma for the affine measure setting with general angle and rational weight. | The three-dimensional lattice theorem alone cannot establish this step. |
| [I.R7](Reading-I-V.pdf#page=19) | Start with a nonparallel nonorthogonal pair. Their plane already has dimension two, so the one-dimensional 45-degree exception never arises. | The extension uses connectedness and spanning. Orthogonal blocks can retain different scales. |
| [I.2–2a](Reading-I-V.pdf#page=20) | Define $\sigma=h_i+h_j$ for two test labels with $|\sigma|\le s_i+s_j$. Compare the annular product, derivative lower bound and midpoint test in separate rows. | The endpoint size bounds give order one. The explicit failed completions give no general endpoint impossibility theorem. |
| [I.4](Reading-I-V.pdf#page=23) | Use $\|F_j-\theta F_j\|_2\to0$ with ordinary geometric pullback. Together with the Cauchy limit it makes $b$ fixed before the witness is normalized. | The variance lower bound, common norm bound, compact patch and shrinking supports remain in force. |
| [II.1](Reading-I-V.pdf#page=25) | Check all three permutations. The second row swaps $YA$ against $BD$, then $XB$ against $DY$. The third finishes with $AB$ against $DX$. Even $d'D$ in row one mixes sides. | Exchange L for same-side blocks alone is inadequate. Six-letter background assumptions remain despite the four-letter final test. |
| [II.2a–c](Reading-I-V.pdf#page=27) | Derive explicit all-order majorants for the Green control and the specified dressed Wick law. The general statement is a conditional sufficient criterion. | General interacting derivative bounds remain unverified. A majorant by itself gives no vanishing initial exchange defect. |
| [III.1](Reading-I-V.pdf#page=35) | Relative entropy and the binary experiment of U.4b detect the same $d(t_j)=o(t_j)$ on short sequences. A lower bound suffices, then iterate the inclusion defect. | No equality of the divergences is asserted. Supremal control and a separate properness check are needed. |
| [III.4c](Reading-I-V.pdf#page=44) | Proof 3 now checks each Guido–Longo premise in a table. Proof 2 projects a graph core before identifying the modular unitaries. | The central sign is determined on the local Hilbert space. Extending equality to the ambient representation requires a further argument such as joint generation. |

The [assumptions table](ASSUMPTIONS.md) covers all 70 sections. In particular II starts from ordered words. Passing from separated signs to Part I uses the diagonal control in U.5 or another extension argument. Identifying two constructions as the same theory requires a correspondence of labeled observables as in U.3.

## 2. The concrete derivative test

For the normalized sum of two Green colors, a crossing pair has weights $+1,+1,-1,-1$ before averaging. Noncrossing pairings survive. In the difference of the orders $ABCD$ and $CABD$, the common pairing cancels. On the separated line with times $1,2,-1,-2-s$ for $0\le s\le1$,
\[
 f(s)=\frac{1}{9(3+s)^2}-\frac{1}{4(4+s)^2},\qquad
 f(0)=-\frac{17}{5184}.
\]
A valid bound is $M_j=(1/81+1/64)(j+1)!3^{-j}$. Its ratios are $(j+1)/3$ and the sum of their reciprocals diverges. Thus this nonzero example passes the regularity test while failing the initial identity required for propagation. The [model calculation](Reading-I-V.pdf#page=29) also treats translated smooth product tests. The separated supports provide a common analytic disk. In the dressed law of [T-II](src/Technical-II/paper.tex#L1553), optional Gaussian edges contribute the partial matching polynomial. Cauchy bounds give $M_j=C j!R^{-j}$ with explicit $C,R$ on that page.

[Exact arithmetic tests](tools/review_checks.py) enumerate all sixteen color strings and three pairings, compute 33 rational positions, check orders 0–32 by independent series convolution and compare the partial matching coefficients with the deletion recursion through 32 slots. These checks test the formulas. The all-order justification is the analytic estimate in the text.

## 3. Primary-source decisions

The comparisons below were made against the original PDFs. [CITATION_CHECK.md](CITATION_CHECK.md) includes full hypotheses, normalizations, downstream deductions and source links. Fingerprints are recorded [separately](qa/reference-hashes.txt).

| Primary text | Result of direct comparison |
|---|---|
| [Guido–Longo §2, Prop. 2.4, Thm. 2.11](https://arxiv.org/pdf/funct-an/9406005v2#page=8) | Correct locators. Cone cyclicity, normal graded locality and modular covariance on all opens are verified on the restricted space. The representation is fixed by all lifted boosts. |
| [Longo–Morinelli–Rehren §9, Cor. 9.2](https://arxiv.org/pdf/1505.01759v3#page=24) | Correct for the chosen free irreducible positive-energy Bose infinite-spin example. A cone intersection and a cone generated by bounded intersections are different constructions. |
| [de Jeu §2, Thm. 2.3](https://arxiv.org/pdf/math/0111019v2#page=5) | Correct for each finite probability marginal with all moments and a Carleman series for each basis direction. Use joint determinacy and polynomial density at $p=2$. |
| [Araki–Zsidó §2(b), Thms. 2.1–2.2](https://arxiv.org/pdf/math/0412061v3#page=7) | Correct sign and logarithm-domain intersection. A bounded faithful state supplies item 2.2(4). Factoriality and strictness remove the central equality summand in item (2). |
| [Nazarov–Sodin–Volberg §2, Lemma 2.1](https://arxiv.org/pdf/math/0208233v2#page=6) | Number correct. Printed (2.2) uses a strict sign. Equality can occur at zero increment. II.2b proves the non-strict estimate, including the complex and finite-order adaptations. |
| [Qiu §4.2, Thm. 4.3](https://arxiv.org/pdf/2611.35889v1#page=15) | Additional scope correction. The source uses three-dimensional lattice-derived data, cubic symmetry and offset $\pi/4$. I.R6 adapts the method and provides its own proof. |

All five requested locators were found. The weaker sign, extra proof steps and specializations above preclude describing all applications as verbatim identities.

## 4. Release validation and integrity

| Check | Observed result |
|---|---|
| Predecessor | 184 manifest entries and 350 recorded input hashes match. Four shared I–II files agree pairwise. |
| Scope and links | 69 inherited section IDs plus II.2c, 453 technical entries, 378 explicit proof ranges and 860 technical labels. The three technical entries lacking printed numbers are located by title. |
| Exact controls | Three permutations, six normal pairs, recut exponent identities, the Legendre gap, 20 transferred values and the II.2c controls. Six in-memory deletions of required corrections were rejected. |
| Rebuild | Three TeX passes per component in isolation. Seven PDFs compared byte for byte. [Page ledger](qa/pdf.tsv) records raster, text, navigation and annotation counts. The assembled book contains 452 technical pages plus 70 synthesis pages and a cover. |
| Release inventory | [Manifest](MANIFEST.sha256) covers all files except itself. The [verification transcript](verification.log) is included. See [reproduction instructions](README.md). |
| Protected contents | The [initial inventory](qa/protected.json) covers 22 trees, 5,004 entries and 4,375 regular files. Paths, types, regular file sizes and all content digests agree. |
| Protected metadata | **Two differences observed.** The [recorded delta](qa/protection-delta.tsv) is separate from the initial inventory. Strict metadata identity fails. |

The empty file `QM_github/01-foundations-free-fields/01-vacuum-time/results-stderr.txt` retained size zero, its original modification time and its SHA-256 digest. Its mode changed from `0644` to `0600`. The parent directory modification time changed from 15 December 2026 at 11:35:12 to 16 December at 16:36:17 KST. The responsible process is unknown. No write or restoration was directed at a protected tree. No other differences were observed in the recorded fields. The initial snapshot was retained unchanged. The standard verifier reports the incident and rejects any additional deviations. The independent strict diagnostic requires exact agreement, including these two fields.

The release status covers the specified document checks, protected contents and arithmetic controls. It gives no new formal proof of the technical archive. Earlier physical simulations, perturbative integrals and Lean workloads were not rerun. No external review service was contacted.
