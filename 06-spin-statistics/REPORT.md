# Goal 2 Summary Report · Reflection Positivity, Charged Fields, and the Spin–Statistics Connection (Long-Form Edition)

**Core Conclusion.** The correspondence between ordered Euclidean words and an observable net holds only under an explicit realization map and reconstruction hypotheses. Reflection positivity (RP) across four $B_4$ directions fixes the square of order-reversing antilinear reflections on each norm quotient ($\Theta_n^2 = +I$). Adding a common projective action reduces the central extension signs of orthogonal reflection pairs from 32 patterns to two ($\kappa = \pm 1$). Fixing the exchange sign of actual charged fields requires additional input connecting charged fields to observables or corresponding asymptotic state conditions. All 25 numbered statements and three unnumbered proofs are presented in full without compression in the 43-page manuscript [paper.pdf](paper.pdf), indexed in [PROOF_INDEX.md](PROOF_INDEX.md).

[English manuscript (43 pp.)](paper.pdf) · [Proof index](PROOF_INDEX.md) · [LaTeX source](paper.tex) · [Reproduction guide](README.md) · [Verification log](verification.log) · [Summary JSON](summary.json)

---

## Axiom Dependencies and Obstructions

| Inputs & Scope | Derived Results | Obstructions / Separate Inputs |
|---|---|---|
| **Basic RP (Axiom E)** · Translation-invariant normalized functional, invertible order-reversing antilinear maps, vacuum-inclusive 4-direction field RP | Four Hilbert quotients and $[\Theta_n^2 F] = [F]$ | Single-direction $Q_{11}$ or observable-only RP does not control arbitrary charged fields; continuous $O(4)$ covariance can fail (Counterexample 1.7) |
| **Projective Action (Axiom P)** · Common scalar relations across charges & conjugates, four nonzero linear norms | Central sign reduction $32 \to 2$: $c_S = c_L = d = \kappa \in \{+1,-1\}$ (verified via $H^2(B_4,\{\pm 1\}) \simeq (\mathbb{Z}/2)^5$) | Individual spin $s$, continuous covariance, and exchange laws remain undetermined |
| **Euclidean Two-Point Route** · Even-pair locality (L), sandwich limit (S4), nonzero contraction | Two-point reversal sign $\eta_2 = \kappa$; exact $\Spin(4)$ lift compatibility on the even subgroup yields $\kappa = (-1)^{2s}$ | Unitary 2-flavor mixture (Counterexample 3.5) satisfies $E_2$ and S4 while violating higher-point exchange |
| **Four Free Propagators** · Trial reversal $\eta = -\epsilon$, constant invertible antilinear label reflection | Complete exclusion of wrong statistics for Scalar, Proca, Dirac, and Weyl kernels ($Q_{11}$ or $Q_{02}/Q_{22}$) | Nonlocal or differential label reflections are outside scope |
| **Higher-Order Route** · L, clustering (K), field RP, nonzero probe with S6, vanishing odd moments, unique continuation | Common transposition sign $\eta$ at all separated points (Theorem 5.4) | S6 encodes asymptotic commutator decay; real analyticity off diagonals is an independent input |
| **Observable-Only & Modular Data** · $(\mathcal{A}, \omega)$ and full standard-pair modular data $(S, J, \Delta)$ | Identical across $P$-twisted extensions $\mathcal{F}' = E + XP$ (Theorem 3.3) | Observable + modular data alone cannot decide relative locality (No-Go) |
| **Operator Rigidity & Reduction** · Frames (N1–N2), $H$-equivariant lift with trivial centralizer $C_G(H) = \{1\}$, scalar center | Exterior automorphism $\beta = \mathrm{id}$, relative locality, spacelike Abelian exchange sign | $\mathbb{Z}_3$ missing-sector lattice (Counterexample 4.8 & Lemma 4.9) obstructs any same-grade relative-local replacement |
| **Parastatistics** · Color-summed bilinears vs. raw multi-flavor products vs. complete DR multiplets | All integer Green orders $p \ge 1$ survive on color sums; S6 on raw 3-flavor products yields $\frac{\|d_RO-Od_R\|_Q^2}{N} = \frac{8(p-1)}{p^2}$ ($p=1$); $d_\rho = p$ for matching irreducible DR multiplets | Flavor multiplicity of a single 1D charge is not $d_\rho$; canonical equal-time normalization remains free |

---

## Verification Summary

All numerical, algebraic, and symbolic checks are consolidated in [code/reproduce.py](code/reproduce.py) and independently audited by [verify.py](verify.py):
- **32/32** data files reproduced byte-for-byte across two independent runs (**27 CSV tables, 1,120 rows**).
- **1,280** RP Gram blocks, **640** square spectra, **498** modular GNS basis units, **96** exact 6-point Gram matrices, **64** polar factor tests.
- **384** $B_4$ group elements, **32** marked central extension classes, **589,824** cocycle checks per class, **14** 65-digit Dirac Bessel gaps, and **6×6** Gaussian scalar Weyl Gram matrix (PSD, rank 5).
- **51/51** SHA-256 checksums in [MANIFEST.sha256](MANIFEST.sha256) verified (`All checks passed.`).
