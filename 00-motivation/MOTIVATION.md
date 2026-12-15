# Motivation: How Far Does Reflection Positivity Constrain Spacetime Covariance and Causal Structure?

## 1. The Core Question

In standard Euclidean quantum field theory (Osterwalder–Schrader reconstruction), two structural assumptions are usually imposed **together from the outset**:

1. **Continuous rotational symmetry $O(4)$** (the Euclidean counterpart of Lorentz invariance and a common speed of light $c$).
2. **Reflection Positivity (RP)** along a **single Euclidean time axis ($e_0$)**.

This project separates the two assumptions and asks:

> **"Without assuming $O(4)$ rotational symmetry or a common speed of light in advance, how much of spacetime covariance, a common causal cone, and isotropy of interacting higher-point correlation functions is forced solely by Reflection Positivity along a finite set of hyperplanes (specifically, the four simple reflections of $B_4$)?"**

---

## 2. Why One Direction of Reflection Positivity Is Not Enough

Even if a free quantum field system satisfies equal-time canonical commutation/anticommutation relations, positive energy, finite propagation speed, and single-axis RP along $e_0$, **multiple distinct characteristic speeds can coexist**:

- **Multi-scalar counterexample (`01-foundations-free-fields/06-scalar-5B`):** A 3+1D free theory mixing two real scalars of different masses preserves the same Fock vacuum and passes single-axis RP, yet exhibits two distinct high-momentum speeds $c_- = 1$ and $c_+ = \sqrt{3}$.
- **Fermion and vector counterexamples (`03-fermion-time`, `04-vector-time`):** Single-axis constraints and finite propagation allow helicity-split Dirac speeds ($1$ and $1/2$) and Proca polarization mixing with multiple inner wavefronts.

Thus, **single-direction RP does not force a common light cone.**

---

## 3. $B_4$ Four-Direction Reflections and the Five-Phase Program

Coordinate-axis reflections alone cannot compare different spacetime directions. We therefore impose RP along the **four simple reflection normals** generating the signed coordinate-permutation group $B_4$ in 4D Euclidean/affine space:

$$
e_0, \qquad \frac{e_0 - e_1}{\sqrt{2}}, \qquad \frac{e_1 - e_2}{\sqrt{2}}, \qquad \frac{e_2 - e_3}{\sqrt{2}}.
$$

We track what these four reflections force — and where exact boundaries remain — across five phases:

1. **01 · Foundations — Free Fields (`01-foundations-free-fields`):** Classify the freedom left by finite propagation and single-axis RP in scalar, fermion, and Maxwell/Proca free fields, and construct explicit multi-speed counterexamples.
2. **02 · Two-Point Covariance (`02-two-point-covariance`):** Prove that $B_4$ four-direction RP forces $O(4)$ covariance and a common causal cone for scalar, fermion, and vector two-point functions, and recover the common metric from affine level-set reflections alone without an a priori Euclidean inner product.
3. **03 · Quantitative Stability and RG Flow (`03-stability-and-rg`):** Separate anti-Hermitian defects ($h = \Theta(\Delta)$) from negative-eigenvalue defects ($d = \Theta(\Delta^2)$) under approximate RP, extend stability to continuous Källén–Lehmann (KL) spectra, and track defect decay as velocity ratios converge ($r \to 1$) in 1-loop Yukawa and $U(1)$ QED RG flows.
4. **04 · Interacting Higher-Point Functions (`04-interacting-higher-point`):** Given an isotropic two-point function, determine whether $B_4$ polynomial RP alone rules out anisotropic 3- and 4-point interaction vertices — first for free/finite-pole $S_2$ (`6C-N3`) and then for continuous KL spectra (`6C-N4`).
5. **05 · Addenda and Unified Benchmarks (`05-addenda`):** Test mixed anisotropic 4-point vertices between two scalars of unequal mass ($m_1 \neq m_2$), probe the triple-coincidence contact-term boundary for slow logarithmic KL tails, and benchmark five representative anisotropic vertices on a unified 4D test-function basis.
