# Assumptions, Derived Conclusions, and Open Boundaries

[Overview](README.md) · [Integrated Assumptions Ledger](final-I-V/ASSUMPTIONS.md) · [Lean 4 Tier 3 Contracts](lean-I-V/LeanIV/Tier3Interfaces.lean) · [6C Formulation](02-two-point-covariance/02-6C-final/REPORT.md) · [N4 Summary](04-interacting-higher-point/02-6C-N4/RESULTS.md)

## Reflection Positivity Setup

For a unit normal $n$, let $r_n x = x - 2(n\cdot x)n$, and let $\Theta_n$ be the field reflection combining coordinate reflection $r_n$ with complex conjugation. For any polynomial observable $F$ supported in the open half-space $n\cdot x > 0$, Reflection Positivity (RP) requires

$$
Q_n(F,F) = \mathbb{E}[(\Theta_n F)F] \ge 0.
$$

Linear tests probe only the 2-point function; polynomial tests up to degree $3$ probe up to the 6-point function. **Ordinary probability positivity** ($\mathbb{E}[|F|^2] \ge 0$, without reflection) is a separate condition.

The $B_4$ simple reflection normals used throughout this archive are:

$$
e_0, \qquad \frac{e_0 - e_1}{\sqrt{2}}, \qquad \frac{e_1 - e_2}{\sqrt{2}}, \qquad \frac{e_2 - e_3}{\sqrt{2}}.
$$

These four reflections generate the signed coordinate-permutation group $B_4$. Coordinate-axis reflections alone cannot permute axes. The $45^\circ$ normal $(e_0+e_1)/\sqrt{2}$ in Demo 2 is conjugate to $(e_0-e_1)/\sqrt{2}$.

---

## Phase-by-Phase Inputs and Verdicts

### Free Fields and Common Speed

The earliest two models (`vacuum-time`, `multi-vacuum`) are in 1+1D; `fermion-time`, `vector-time`, `scalar-5A`, and `scalar-5B` are in 3+1D. Equal-time canonical fields, translation invariance, and state/generator classes are fixed, and positivity, finite propagation, and forward-spectrum conditions are tested separately.

In [5B §1](01-foundations-free-fields/06-scalar-5B/REPORT.md), $P(k)=\operatorname{diag}(1,4)+|k|^2 G$ with $G=\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$ gives a positive-energy local system that passes single-axis RP while carrying two distinct high-momentum speeds $1$ and $\sqrt{3}$. In [6A](02-two-point-covariance/01-euclidean-6/REPORT.md), tilted reflections break Hermiticity of the complex symmetric kernel, and the real symmetric part obtained by pairing opposite tangent momenta exhibits a negative eigenvalue at $45^\circ$.

### Geometry and Two-Point Functions

- **Affine starting point (`03-affine-final` Theorem M′):** Given 4D affine space, translations, reflection maps, and a nonvanishing decaying scalar density (locally integrable, continuous away from $0$), the level sets of the density reconstruct a positive metric preserved by the reflection group, unique up to overall scale when the group is irreducible.
- **Euclidean starting point (`02-6C-final` Theorems M, F, V, T):** Given a 4D Euclidean metric, common units, and linear RP for an irreducible finite Coxeter group (such as $B_4$), Theorem M yields an $O(4)$-invariant Källén–Lehmann (KL) representation $C(p)=\int (|p|^2+\lambda)^{-1}d\rho(\lambda)$. Theorems F and V derive Clifford structure for fermions and common causal cones for vector/2-form fields; spin-2 exceptions are classified in §T.
- **What is not derived:** Numerical value of the speed of light $c$ and the choice of spacetime units are external inputs; using common reflections across species fixes the relative cone geometry.

### Stability and Renormalization Group

Under approximate RP, the anti-Hermitian defect $h = \Theta(\Delta)$ and the negative-eigenvalue defect $d = \Theta(\Delta^2)$ measure distinct aspects of symmetry breaking. Small finite-compression defects do not automatically imply global rotational stability (e.g., the 24-line tube counterexample in `rp-stability-final` §3). In `kl-stability`, $d = \Theta(\Delta^2)$ is shown to be equivalent to discrete spectra. In `yukawa-rg` and `qed-rg`, velocity ratios converge to $1$ in the infrared of specified massless 1-loop critical models, with logarithmic defect decay in 4D.

---

## Interacting 4-Point Functions (`6C-N3`, `6C-N4`, `05-addenda`)

- **`6C-N3` (Free / Finite-Pole $S_2$):** A filter $D=-\Delta+m^2$ applied to one field creates a null state $Q_{11}=0$. Positive semidefiniteness then forces $Q_{13}=0$, eliminating all anisotropic derivative 4-point vertices regardless of $Q_{33}$ (Theorems F, P, S, V). Without ordinary probability positivity, an anisotropic triple-coincidence contact term can pass all polynomial RP checks.
- **`6C-N4` (Continuous KL $S_2$):** Continuous spectra eliminate null states ($Q_{11} > 0$). Using reflection semigroups, energy cones, complex-angle analytic continuation, and quaternion spherical-harmonic degree bounds, `6C-N4` proves **$O(4)$ covariance of $S_4$ at non-coincident points** (Theorems F3′, F2) without assuming a mass gap or ergodicity. Numerically, $\mathcal{R} = |Q_{13}|^2/(Q_{11}Q_{33}) > 1$ triggers RP violation ($\mathcal{R}=50.4701$ at $L=5$ for full KL external lines).

### Open Boundaries

1. **Triple-coincidence contact terms:** Under a UV power-law decay $C(P_i)=O(P_i^{-2\gamma})$ ($\gamma>0$) or a 6th-moment time-boundary condition, full distributional $O(4)$ invariance of $S_4$ holds. For arbitrarily slow logarithmic tails without these conditions, whether a triple-coincidence term $\delta(x_2-x_1)\delta(x_3-x_1)L_R(x_1-x_4)$ can survive in a genuine probability field remains open.
2. **Higher moments ($n \ge 6$):** Extending 4-point covariance to all $n \ge 6$ requires additional conditions (such as bounded-observable RP or Carleman moment determinacy) due to moment indeterminacy.
3. **Verification scope:** All numerical checks verify stored tables and independent high-precision/quadrature consistency (`18/18 PASS`). Independent peer review of the infinite-dimensional analytic proofs remains a separate step.

---

## Spin–Statistics and Charged Extensions (`06-spin-statistics`, Goal 2)

- **What $B_4$ RP + Projective Action Derive:** Under order-reversing antilinear RP with vacuum, $\Theta_n^2 = +I$ on each norm quotient, and $32$ central sign patterns of $B_4$ reduce to $2$ ($\kappa = \pm 1$). For four fixed free kernels (Scalar, Proca, Dirac, Weyl), any constant invertible antilinear label reflection fails for wrong exchange ($\eta = -\epsilon$).
- **Observable-Only No-Go & Obstructions:** Observable data $(\mathcal{A}, \omega)$ and full standard-pair modular data $(S, J, \Delta)$ are identical across $P$-twisted extensions $\mathcal{F}' = E + XP$ (Theorem 3.3). On an infinite $\mathbb{Z}_3$ lattice missing a charge sector, an exterior automorphism $\beta$ obstructs any same-grade relative-local replacement (Counterexample 4.8, Lemma 4.9).
- **Conditional Bridges & Parastatistics:** Weakening rigidity via $C_G(H)=\{1\}$ (Corollary 4.3) or imposing asymptotic tests $S_4/S_6$ + continuation (Theorems 5.2, 5.4) yields $\eta = \eta_2 = \kappa = \kappa_\rho = (-1)^{2s}$ under exact spin compatibility (Theorem 2.4) and Abelian DHR transportability (Corollary 5.7). Color-summed bilinears preserve all integer Green orders $p \ge 1$, while raw 3-flavor $S_6$ probes detect $p=1$ via $8(p-1)/p^2$. Canonical equal-time normalization remains free.
