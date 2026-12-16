# How Far Does Reflection Positivity Constrain Time and Causal Structure?

Can two fields that preserve the same vacuum and propagate within a finite light cone have different characteristic speeds? **Yes.** In a mixed two-scalar free model, the speeds $1$ and $\sqrt{3}$ coexist. Yet the moment we also require reflection positivity across a hyperplane tilted at $45^\circ$ to the time axis, a negative reflection norm appears. Starting from such counterexamples, this repository traces the exact assumptions needed to recover continuous $O(4)$ rotational covariance, a common causal cone, and isotropy of interacting 4-point functions from finite-direction reflection positivity (RP).

[Motivation](00-motivation/MOTIVATION.md) · [Assumptions & Limits](ASSUMPTIONS_AND_LIMITS.md) · [Integrated Parts I–V (PDF)](final-I-V/Integrated-I-V.pdf) · [Reading Edition (PDF)](final-I-V/Reading-I-V.pdf) · [Lean 4 Formalization](lean-I-V/README.md) · [Comprehensive Overview PDF](OVERVIEW.pdf)

*(Note: Root documentation, `00-motivation/MOTIVATION.md`, `OVERVIEW.pdf`, `05-addenda/REPORT.md`, `06-spin-statistics/`, `final-I-V/`, and `lean-I-V/` are in English. Archived technical reports and papers inside `01`–`04` retain their original Korean text to preserve `MANIFEST.sha256` integrity.)*

## Integrated Edition (Parts I–V) & Lean 4 Formalization

- **[final-I-V (v1.0)](final-I-V/README.md):** Complete 5-part research edition ([Reading Edition, 71 pp](final-I-V/Reading-I-V.pdf) · [Integrated Edition, 523 pp](final-I-V/Integrated-I-V.pdf)) unifying Euclidean $B_4$ reflection positivity, spin–statistics and local charges, modular emergence of $SO^+(1,3)$ and local fields, finite-cut pre-modular obstructions, and informational emergence from time records. Includes [Proof Index](final-I-V/PROOF_INDEX.md), [Assumptions Ledger](final-I-V/ASSUMPTIONS.md), [Audit Report](final-I-V/AUDIT_REPORT.md), and [Primary-Source Comparison](final-I-V/CITATION_CHECK.md).
  - Volumes: [Part I](final-I-V/Part-01-I.pdf) · [Part II](final-I-V/Part-02-II.pdf) · [Part III](final-I-V/Part-03-III.pdf) · [Part IV](final-I-V/Part-04-IV.pdf) · [Part V](final-I-V/Part-05-V.pdf)
- **[lean-I-V (Lean 4.36.0 + Mathlib)](lean-I-V/README.md):** Machine-checked formalization of **124 theorems** (34 inherited from Part V + 90 new across Common U, Parts I–V, and Bridge), with `0` `sorry`, `0` custom axioms (`propext`, `Classical.choice`, `Quot.sound` only), `176/176` `#print axioms` reports, and `8/8` independent kernel module replays. External infinite-dimensional operator-algebraic and analytic inputs are explicitly isolated in [Tier3Interfaces.lean](lean-I-V/LeanIV/Tier3Interfaces.lean) (with the non-strict Bang/NSV estimate discharged by `LeanIV.verifiedNSV`). See [PROOF_MAP.md](lean-I-V/PROOF_MAP.md) for the exact theorem-by-theorem mapping.

## Research Phases (Parts I–V + Archive)

| Phase | Question | Result and Next Step |
|---|---|---|
| [00 Motivation](00-motivation/MOTIVATION.md) | What remains when $O(4)$ symmetry is dropped from OS reconstruction? | Separates rotational invariance from RP and formulates the $B_4$ 4-direction problem. [Plan](00-motivation/revised-research-plan.md) · [Shear & Reflection](00-motivation/gaussian-shear-and-reflection.md) |
| [Part I · Euclidean RP](final-I-V/Part-01-I.pdf) (`01`–`04`) | Does $B_4$ RP determine $O(4)$ covariance and 4-point isotropy? | Proves $O(4)$ KL representation, causal cones, and non-coincident 4-point covariance (`N3`, `N4`); triple-coincidence contact boundary remains open for slow tails. |
| [Part II · Statistics & Charges](final-I-V/Part-02-II.pdf) (`06`) | Do $B_4$ RP and observable locality force spin–statistics and CCR/CAR? | Reduces $B_4$ central signs $32\to 2$ ($\kappa=\pm1$), rules out wrong statistics for four free kernels, and gives conditional bridges via $S_4/S_6$ and $C_G(H)=\{1\}$. |
| [Part III · Modular Emergence](final-I-V/Part-03-III.pdf) | What spacetime geometry and local fields emerge from modular inclusions? | Derives $d = 1 + \operatorname{rank} R$, $SO^+(1,3)$, hyperplane RP, and local Dirac/Weyl/Proca/Maxwell approximants from half-sided modular inclusions (HSMI). |
| [Part IV · Finite Cuts](final-I-V/Part-04-IV.pdf) | When do finite lattice/tensor cuts fail to recover HSMI? | Establishes critical leakage saturation $\delta_N(t)\to 1$, noncommuting detuned limits, and why DPI/SSA/Markov saturation alone is insufficient. |
| [Part V · Time Records](final-I-V/Part-05-V.pdf) | Can $\mathrm{III}_1$ HSMI and $SO^+(1,3)$ emerge from time records without spatial cuts? | Derives $\mathrm{III}_1$ HSMI via Paley–Wiener + time records, proves 3-route complex structure and sharp multidirectional constants ($256/567$, $128/21$), and constructs the infinite-spin bounded-region obstruction (`V.5c`). |

## Quickstart

Verified on Python 3.13.2 (macOS / Linux). The three demos require NumPy and SciPy; the full verification suite also uses SymPy and mpmath.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python quickstart/demo1_multi_speed_counterexample.py
python quickstart/demo2_b4_rp_kills_anisotropy.py
python quickstart/demo3_interacting_4pt_distance.py
python scripts/verify_all.py
```

To test reflection positivity (RP), pick observables $F_i$ supported in the positive half-space. Let $\Theta$ combine hyperplane reflection with complex conjugation; then $Q_{ij} = \langle (\Theta F_i) F_j \rangle$ must be Hermitian positive semidefinite. **A single negative eigenvalue refutes the model.** Passing on a finite sample only verifies RP on that test subspace.

| Demo | What It Shows |
|---|---|
| [Two Speeds](quickstart/demo1_multi_speed_counterexample.py) | Computes the `5B` time-axis Gram matrix and 3D radial pulse: at $t=1$ (initial radius $0.3$), both fields carry signal at $r=1.7$ while vanishing beyond $0.3+\sqrt{3}$. |
| [Tilted Reflection](quickstart/demo2_b4_rp_kills_anisotropy.py) | Pairs $\pm$ tangent momenta of the slow eigenmode. At $45^\circ$, the real symmetric part has minimum eigenvalue $\approx -3.72 \times 10^{-5}$, compared against an equal-speed control. |
| [4-Point Distance Competition](quickstart/demo3_interacting_4pt_distance.py) | Evaluates `N3` exact-null rows and `N4` distance competition ($\mathcal{R} = |Q_{13}|^2/(Q_{11}Q_{33})$). For the full KL external line, $\mathcal{R}$ grows from $0.288$ at $L=3$ to $4.166$ at $L=4$ and $50.47$ at $L=5$ ($\det Q < 0$). |

## Reading Guide

- **Physicists:** Start with [OVERVIEW.pdf](OVERVIEW.pdf), then check mass mixing in [5B §1](01-foundations-free-fields/06-scalar-5B/REPORT.md), [6A](02-two-point-covariance/01-euclidean-6/REPORT.md), [Yukawa](03-stability-and-rg/04-yukawa-rg/REPORT.md), [QED](03-stability-and-rg/05-qed-rg/REPORT.md), [N4 Summary](04-interacting-higher-point/02-6C-N4/RESULTS.md), and [Addenda](05-addenda/REPORT.md).
- **Mathematicians:** Check the exact hypotheses in [ASSUMPTIONS_AND_LIMITS.md](ASSUMPTIONS_AND_LIMITS.md), then inspect [6C Theorems M·F·V](02-two-point-covariance/02-6C-final/REPORT.md), [Affine Metric §1B](02-two-point-covariance/03-affine-final/REPORT.md), [N3 §§4–6](04-interacting-higher-point/01-6C-N3/REPORT.md), and [N4 Core Proof](04-interacting-higher-point/02-6C-N4/PROOF.md).
- **Numerical Reproducibility:** Run the three quickstart demos, then inspect [verification/verify_all.log](verification/verify_all.log), [verification/6C-N3.log](verification/6C-N3.log), [verification/6C-N4.log](verification/6C-N4.log), and [05-addenda/verification.log](05-addenda/verification.log).

## Module Index (18 Canonical Modules + Addenda)

- **01**　[vacuum-time](01-foundations-free-fields/01-vacuum-time/README.md) → [multi-vacuum](01-foundations-free-fields/02-multi-vacuum/README.md) → [fermion-time](01-foundations-free-fields/03-fermion-time/README.md) → [vector-time](01-foundations-free-fields/04-vector-time/README.md) → [scalar-5A](01-foundations-free-fields/05-scalar-5A/README.md) → [scalar-5B](01-foundations-free-fields/06-scalar-5B/README.md)
- **02**　[euclidean-6](02-two-point-covariance/01-euclidean-6/README.md) → [6C-final](02-two-point-covariance/02-6C-final/README.md) → [affine-final](02-two-point-covariance/03-affine-final/README.md)
- **03**　[rp-stability-final](03-stability-and-rg/01-rp-stability-final/README.md) → [spin-stability-final](03-stability-and-rg/02-spin-stability-final/README.md) → [kl-stability](03-stability-and-rg/03-kl-stability/README.md) → [yukawa-rg](03-stability-and-rg/04-yukawa-rg/README.md) → [qed-rg](03-stability-and-rg/05-qed-rg/README.md) → [multi-threshold-rg](03-stability-and-rg/06-multi-threshold-rg/README.md)
- **04**　[6C-N3 (Finite Poles)](04-interacting-higher-point/01-6C-N3/README.md) → [6C-N4 (Continuous KL)](04-interacting-higher-point/02-6C-N4/README.md)　*(Spin/gauge/Higgs extension `03-6C-N5/` planned)*
- **05**　[Addenda: Two-Mass Mixing, Triple-Contact Probe, Vertex Benchmark](05-addenda/REPORT.md)
- **06**　[Spin–Statistics & Charged Fields (Goal 2, AQFT Integration)](06-spin-statistics/README.md) · [Manuscript (PDF)](06-spin-statistics/paper.pdf)

The unified verifier [scripts/verify_all.py](scripts/verify_all.py) runs each module's `verify.py` in a fresh Python process and checks `MANIFEST.sha256` (`PASS 18/18   FAIL 0`).
