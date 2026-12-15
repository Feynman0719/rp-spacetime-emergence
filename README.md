# How Far Does Reflection Positivity Constrain Time and Causal Structure?

Can two fields that preserve the same vacuum and propagate within a finite light cone have different characteristic speeds? **Yes.** In a mixed two-scalar free model, the speeds $1$ and $\sqrt{3}$ coexist. Yet the moment we also require reflection positivity across a hyperplane tilted at $45^\circ$ to the time axis, a negative reflection norm appears. Starting from such counterexamples, this repository traces the exact assumptions needed to recover continuous $O(4)$ rotational covariance, a common causal cone, and isotropy of interacting 4-point functions from finite-direction reflection positivity (RP).

[Motivation](00-motivation/MOTIVATION.md) · [Assumptions & Limits](ASSUMPTIONS_AND_LIMITS.md) · [Comprehensive Overview PDF](OVERVIEW.pdf) · [Verification Log](verification/verify_all.log) · [Quickstart Output](verification/quickstart.log)

*(Note: Root documentation, `00-motivation/MOTIVATION.md`, `OVERVIEW.pdf`, `05-addenda/REPORT.md`, and `06-spin-statistics/` are in English. Archived technical reports and papers inside `01`–`04` retain their original Korean text to preserve `MANIFEST.sha256` integrity.)*

## Five Phases

| Phase | Question | Result and Next Step |
|---|---|---|
| [00 Motivation](00-motivation/MOTIVATION.md) | What remains when $O(4)$ symmetry is dropped from OS reconstruction? | Separates rotational invariance from RP and formulates the $B_4$ 4-direction problem. [Plan](00-motivation/revised-research-plan.md) · [Shear & Reflection](00-motivation/gaussian-shear-and-reflection.md) |
| [01 Free Fields](01-foundations-free-fields/) | Do equal-time vacuum, positive energy, and finite propagation fix the generator? | Counterexamples with multiple speeds and polarizations survive, even under single-axis RP. |
| [02 Two-Point Covariance](02-two-point-covariance/) | What changes when RP is imposed along multiple directions in one geometry? | Irreducible finite reflection groups ($B_4$) + regularity force $O(4)$ two-point covariance and a common metric. |
| [03 Stability & RG](03-stability-and-rg/) | Can approximate RP control speed differences and RG flows? | Separates $h$ and $d$ defects; velocity ratios converge to $1$ in 1-loop Yukawa and QED flows. |
| [04 Higher-Point Functions](04-interacting-higher-point/) | Can anisotropic 4-point vertices survive above an isotropic 2-point function? | Ruled out at non-coincident points for finite poles (`N3`) and continuous KL spectra (`N4`); triple-coincidence contact boundary remains open for slow tails. |
| [06 Spin–Statistics (Goal 2)](06-spin-statistics/) | Do $B_4$ RP and observable locality alone force spin–statistics and CCR/CAR? | Reduces $B_4$ central signs $32\to 2$ ($\kappa=\pm1$) and rules out wrong statistics for four free kernels; observable/modular data alone yield a No-Go for relative locality, with conditional bridges via $S_4/S_6$ and $C_G(H)=\{1\}$. |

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
