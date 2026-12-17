# Emergence of Spacetime from Quantum States and Reflection Positivity

[한국어 README (README_KO.md)](README_KO.md) · [Integrated Parts I–V (PDF)](final-I-V/Integrated-I-V.pdf) · [Part VI A (PDF)](goal6-local-algebras/Technical-VI.pdf) · [Part VI B (PDF)](goal6b-intrinsic-letters/Technical-VI-B.pdf) · [Lean 4 Formalizations](#lean-4-formalization) · [Assumptions & Limits](ASSUMPTIONS_AND_LIMITS.md)

**Core Question:** *Given only observation records and quantum-state positivity, what minimal comparison conditions determine spacetime symmetry ($SO^+(1,3)$, $O(4)$), spatial dimension, spin–statistics, and a local net of observables (AQFT)—and where exactly do those conditions fail?*

This repository contains the **v1.0 integrated five-part research edition** (`final-I-V`), **Part VI A** (bounded local algebras & intrinsic dimension, `goal6-local-algebras`), **Part VI B** (intrinsic selection of physical letters, `goal6b-intrinsic-letters`), and **568 machine-checked Lean 4 theorems** across the three Lean suites.

---

## Repository Structure

| Directory | Contents | Verification |
|---|---|---|
| [`final-I-V/`](final-I-V/README.md) | Integrated Parts I–V (`v1.0`): Reading Edition (71 pp), Integrated Edition (523 pp), 5 separate volumes, LaTeX sources, proof index, assumptions ledger, audit report, and primary-source check | `64/64` SHA-256, `7/7` PDF rebuilds |
| [`lean-I-V/`](lean-I-V/README.md) | Lean 4.36.0 + Mathlib formalization of **124 theorems** (34 inherited from Part V + 90 new across Common U, Parts I–V, and Bridge) | `0` `sorry`, `0` custom axioms (`177/177` `#print axioms`, `8/8` kernel replays) |
| [`goal6-local-algebras/`](goal6-local-algebras/README.md) | **Part VI A:** Bounded double-cone nontriviality/joint cyclicity (`A1`) & intrinsic dimension invariants (`A2`), Technical Paper (78 pp), Summary (11 pp), external hypothesis comparison, Python checks, and **120 Lean 4 theorems** | `19` Python check groups (`416` CSV rows), `120/120` Lean theorems (`20` modules), `101/101` SHA-256 |
| [`goal6b-intrinsic-letters/`](goal6b-intrinsic-letters/README.md) | **Part VI B:** Intrinsic limits of $(\mathcal{H}, H, \omega)$ (`B1`), probe-response reconstruction & spectral conditions (`B2`), updated `U.6` (`B3`), Technical Paper (112 pp), Summary (16 pp), Python checks, and **324 Lean 4 theorems** | `69` Python check groups (`1,378` CSV rows), `324/324` Lean theorems (`38` modules), `181/181` SHA-256 |
| [`goal7-boost-relaxation/`](goal7-boost-relaxation/README.md) | **Part VII:** Dependency ladder for Part VI A (`96` entries), residual group $U=U_0 R$ & $\|V_W(r)-I\|<2$ rigidity, Borchers-level bounded dimension recovery, 5-model Markov/nuclearity tests, `(L)` decomposition, and **23 Lean 4 supporting lemmas** | Python finite suite passed, `23/23` Lean lemmas (`3` modules), `61/61` SHA-256 |

---

## Research Overview (Parts I–VI)

| Part | Volume | Main Results & Exact Boundaries |
|---|---|---|
| **Common U** | [Integrated pp. 2–10](final-I-V/Integrated-I-V.pdf#page=2) | Compactness (`U.2`), C*-algebraic square-root identification (`U.3`), binary operational distance & time composition (`U.4`, `U.4b`), graded extension (`U.5`), contact-term counterexample (`U.5b`), conditional synthesis (`U.6`). |
| **Part I** | [Part-01-I.pdf](final-I-V/Part-01-I.pdf) | Euclidean $B_4$ reflection positivity $\to$ continuous $O(4)$ rotational covariance and common causal cones; KL continuous spectra, non-coincident 4-point covariance, and contact/Carleman boundaries. |
| **Part II** | [Part-02-II.pdf](final-I-V/Part-02-II.pdf) | $B_4$ central sign reduction $32\to 2$ ($\Theta_n^2 = +I$, $\kappa = \pm 1$), exclusion of wrong statistics for free kernels, observable-only No-Go for relative locality, and conditional $S_4/S_6$ · $C_G(H)=\{1\}$ · DHR bridges. |
| **Part III** | [Part-03-III.pdf](final-I-V/Part-03-III.pdf) | Modular emergence from half-sided modular inclusions (HSMI): $d = 1 + \operatorname{rank} R$, $SO^+(1,3)$ covariance, simultaneous hyperplane RP, and local Dirac/Weyl/Proca/Maxwell approximant sequences. |
| **Part IV** | [Part-04-IV.pdf](final-I-V/Part-04-IV.pdf) | Pre-modular limits of finite lattice/tensor-product cuts: critical leakage saturation $\delta_N(t)\to 1$, noncommuting detuned limits, and insufficiency of DPI/SSA/Markov saturation alone. |
| **Part V** | [Part-05-V.pdf](final-I-V/Part-05-V.pdf) | Informational emergence from time-record algebras $\mathcal{M}_a = \{X(t):t>a\}''$ + Paley–Wiener: $\mathrm{III}_1$ proper HSMI without spatial cuts, 3-route complex structure, optimal multidirectional constants ($256/567$, $128/21$), and the Longo–Morinelli–Rehren infinite-spin double-cone obstruction (`V.5c`). |
| **Part VI A** | [Technical-VI.pdf](goal6-local-algebras/Technical-VI.pdf) · [Summary](goal6-local-algebras/K-VI.pdf) | Massive Lechner-deformation counterexample with $B(O)=\mathbb{C}I$ (Thm 2.5); single unit-cost necessary & sufficient criterion $J_1$ for bounded nontriviality & joint cyclicity (Thms 3.12–3.13); 3-pair infinite-spin detection (Thm 4.13); intrinsic dimension invariants $d_B, d_\omega, d_\Delta=v_\Delta/2=d, d_W$ (Thms 7.8, 7.11); 4D helicity tower vs. 6D scalar time-axis isomorphism (Thm 11.12). |
| **Part VI B** | [Technical-VI-B.pdf](goal6b-intrinsic-letters/Technical-VI-B.pdf) · [Summary](goal6b-intrinsic-letters/K-VI-B.pdf) | No-Go for intrinsic standard-algebra selection from $(\mathcal{H},H,\omega)$ alone (`B1`: Thms 2.2, 2.5–2.11); probe-response reconstruction & uniform finite-order recovery iff continuous spectrum exists (Thms 4.1, 4.33); 2-axis resolution of 4D vs. 6D (Thm 5.2); rest-frame generation equivalence `(RG)` $\iff E_{\mathrm{loc}}=1$ (Thm 8.7); irrational-ratio clock test & rank-1 perturbation counterexamples (Thms 11.5–11.8). |
| **Part VII** | [Technical-VII.pdf](goal7-boost-relaxation/Technical-VII.pdf) · [Brief](goal7-boost-relaxation/K-VII.pdf) · [Ladder](goal7-boost-relaxation/DEPENDENCIES.md) | Exhaustive `W`/`GMA`/`Borchers` audit of Part VI A; residual Lorentz classification $U=U_0 R$ and sharp rigidity $\|V_W(r)-I\|<2\implies$ exact BW; Borchers-level replacement of VI A §7 bounded dimension recovery; 5-model Markov/nuclearity tests; decomposition of `(L)` into $K_1=\mathcal{H}$ vs. $K_\infty=\mathcal{H}$. |

---

## Lean 4 Formalization

All three Lean 4 suites use **Lean 4.36.0** and **Mathlib** (`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`), compiled with `-DautoImplicit=false -DwarningAsError=true`, `0` `sorry`/`admit`, `0` custom axioms, and only `[propext, Classical.choice, Quot.sound]`:

- **[`lean-I-V`](lean-I-V/PROOF_MAP.md):** **124 theorems** (Common U + Parts I–V + Bridge; external Tier 3 contracts isolated in [Tier3Interfaces.lean](lean-I-V/LeanIV/Tier3Interfaces.lean), with `NSV` discharged by `LeanIV.verifiedNSV`).
- **[`goal6-local-algebras/lean`](goal6-local-algebras/lean/PROOF_MAP.md):** **120 theorems** in 20 modules.
- **[`goal6b-intrinsic-letters/lean`](goal6b-intrinsic-letters/lean/PROOF_MAP.md):** **324 theorems** in 38 modules.
- **[`goal7-boost-relaxation/lean`](goal7-boost-relaxation/lean/PROOF_MAP.md):** **23 supporting lemmas** in 3 modules.
- **Total:** **591 machine-checked theorems/lemmas** (infinite-dimensional operator-algebraic and continuum analytic proofs remain in the TeX manuscripts).
