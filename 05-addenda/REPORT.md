# Where Reflection Positivity Breaks: Mixed-Mass Interactions and Triple-Coincidence Contact Terms

**Summary** · [Mixed Scalars](#mixed) · [Time Boundary](#boundary) · [Five-Candidate Benchmark](#bench) · [Reproducibility](#run)

1. For two scalar fields of masses $1$ and $2$, an anisotropic mixed 4-point interaction violates polynomial reflection positivity (RP) while preserving isotropic 2-point functions. Even in a genuine probability field realization (`mixed_law`), violation is detected along the time axis at degree $2$ for $L=1$ and degree $3$ for $L=5$ when a low-mass continuum is present.
2. For a slow logarithmic KL tail, keeping the same triple-coincidence contact term while changing the connected 6-point term alters the RP verdict, and two models with the exact same reflection Gram matrix exhibit different 6th-moment divergence rates ($\epsilon^{-2}$ vs constant) under one-sided time-boundary tests. **All three formal candidates containing the contact term violate ordinary probability positivity.**
3. We reproduce the `N4` single-field continuous-KL distance-competition ratio $\mathcal{R} = 50.47007358$ at $L=5$. Including two degree-2 states in the same basis already yields a negative eigenvalue in $Q_{22}$ ($-0.310562$). No negativity is detected for the full `E1` continuous Gaussian mixture.

## Unified Test Protocol

$\Theta_n$ denotes reflection across the hyperplane through the origin with unit normal $n$, ordered as $e_0, d_{01}, d_{12}, d_{23}$ where $d_{ij} = (e_i - e_j)/\sqrt{2}$. A violation in any one of the four directions suffices. **First degree** means the lowest maximum polynomial degree ($1, 2, 3$) in the fixed basis at which a negative eigenvalue appears; it is not minimized over all possible test functions.

For both the mixed-scalar and single-scalar benchmarks, we use the smooth compact bump $f(x) = \exp(1 - 1/(1 - r^2/0.7^2))$ for $r = |x - Ln| < 0.7$ and $0$ outside, with center separation $2L$. Let $D_1 = -\Delta + 1$, $X = \phi_1(D_1 f)$, $Y = \phi_1(f)$, and $Z = \phi_2(f)$ (omitting species subscripts in the single-field case):

| Test Basis | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| Two-field | $X$ | $Y$ | $:X^2:$ | $:Z^2:$ | $:YZ^2:$ |
| One-field | $X$ | $Y$ | $:X^2:$ | $:Y^2:$ | $:Y^3:$ |

Colons denote Appell polynomials defined via $\exp(t\cdot\phi)/\mathbb{E}\exp(t\cdot\phi)$ (or formal series when only moments are given). With $G_\lambda(p) = (p^2+\lambda)^{-1}$ and $b = \langle \Theta_n f, G_1 f \rangle$, we report minimum eigenvalues of the congruence-normalized blocks obtained by rescaling the five states by $\sqrt{b}, \sqrt{b}, \sqrt{2b^2}, \sqrt{2b^2}, \sqrt{6b^3}$ (`data/gram_vertices.csv` stores the raw upper-triangular entries `gij`).

<a id="mixed"></a>
## 1. Mixed 4-Point Vertices with Unequal Masses

With zero cross-covariance, $m_1=1$, $m_2=2$, and $C_a = G_{m_a^2} + W$, we test four choices of $W$: $0$, $0.4 G_{49}$, $0.4 \int_4^5 G_\lambda\,d\lambda$, and $0.4 \int_{49}^{50} G_\lambda\,d\lambda$. External interaction legs use $u_a = G_{m_a^2} * f_a$, and the mixed 1122 connected 4-point term ($\kappa=0.02$) is chosen as:

$$
K_{\rm trace} = \kappa \int u_1^2 \left[(\partial_0 u_2)^2 - \tfrac{1}{3}|\nabla u_2|^2\right] d^4x, \qquad
K_{B_4} = \kappa \sum_{\mu=0}^3 \int (\partial_\mu u_1)^2 (\partial_\mu u_2)^2\,d^4x.
$$

`mixed_law` realizes $K_{B_4}$ as a genuine Poisson–Gaussian probability field (Poisson intensity $\beta^2/\kappa$ per direction $\mu$ with $\beta=0.25$ and independent Gaussian compensation $C_a - \beta p^2 G_{m_a^2}^2 \ge 0$). Because all odd cumulants vanish, $Q_{12} = 0$ identically; violations appear in $Q_{22}$ or the combined degree $1+3$ matrix.

| Extra spectrum $W$ | $L=1$ axis $Q_{22}$ | $L=1$ diag $Q_{22}$ | $L=5$ axis $Q_{22}$ | $L=5$ axis $1+3$ | $L=5$ first degree (all 4 normals) |
|---|---:|---:|---:|---:|---:|
| None (free poles) | $-0.218812$ | $-0.119508$ | $-7.9295\times 10^{-9}$ | $-142.14$ | 2 |
| Second pole ($0.4 G_{49}$) | $-0.212771$ | $-0.113164$ | $-7.9295\times 10^{-9}$ | $-142.14$ | 2 |
| Continuum $[4,5]$ | $-0.00703568$ | $+0.0451518$ | $+3.1570\times 10^{-10}$ | $-142.14$ | 3 |
| Continuum $[49,50]$ | $-0.213097$ | $-0.113505$ | $-7.9295\times 10^{-9}$ | $-142.14$ | 2 |

At $L=5$ along the axis, pairing $Y$ and $:YZ^2:$ already yields $\mathcal{R} \simeq 8.50 \times 10^{12}$.

<a id="boundary"></a>
## 2. Logarithmic KL Tail and Triple-Coincidence Boundary

Connecting to [6C-N4](../04-interacting-higher-point/02-6C-N4/REPORT.md) §§1.54–1.58, 8.27, we take $C(s) = (\log(2+s))^{-1} + G_2 + G_3$ ($s=p^2$) and construct formal moment generating functions with $H_4(p) = \sum_\mu p_\mu^4 - s^2/2$ and $\kappa = 180$:
- `Gaussian` ($\kappa=0$): genuine probability field baseline.
- `drop6` ($U=0$): drops the connected 6-point term; fails RP.
- `source` ($T_\lambda(f) = f + \kappa h(\lambda) H_4(-i\partial)(f^3)$): formally passes RP at all orders.
- `local_shift` ($U' = U - \tfrac{3}{2}\sum_i p_i^6 + 24\sum_{i\neq j} p_i^4 p_j^2$): preserves the exact same reflection Gram matrix as `source` while shifting the local 6-point term.

Testing the smoothed time-boundary observable $X_\epsilon = \phi(f_\epsilon)$ ($\epsilon = 2^{-j}$) from `N4` Eq. (1.136), (1.157) gives (`data/boundary.csv`, `data/boundary_gram6.csv`):

| $j$ | Gaussian ($\epsilon^3 S_6$) | drop6 ($\epsilon^3 S_6$) | source ($\epsilon^3 S_6$) | local_shift ($\epsilon^3 S_6$) | drop6 min (1-time) | drop6 min (3-time) | source min (3-time) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | $9.744\times 10^{-2}$ | $1.404\times 10^{-1}$ | $3.121\times 10^8$ | $2.330\times 10^6$ | $+0.96627$ | $-91.113$ | $9.342\times 10^{-5}$ |
| 4 | $1.233\times 10^{-2}$ | $1.780\times 10^{-2}$ | $1.252\times 10^9$ | $2.272\times 10^6$ | $-0.26604$ | $-40.107$ | $2.189\times 10^{-4}$ |
| 5 | $1.548\times 10^{-3}$ | $2.233\times 10^{-3}$ | $5.013\times 10^9$ | $2.261\times 10^6$ | $-0.24927$ | $-24.615$ | $3.928\times 10^{-4}$ |
| 6 | $1.938\times 10^{-4}$ | $2.794\times 10^{-4}$ | $2.005\times 10^{10}$ | $2.259\times 10^6$ | $-0.14169$ | $-18.826$ | $5.711\times 10^{-4}$ |
| 7 | $2.423\times 10^{-5}$ | $3.494\times 10^{-5}$ | $8.022\times 10^{10}$ | $2.258\times 10^6$ | $-0.06867$ | $-16.363$ | $7.173\times 10^{-4}$ |
| 8 | $3.030\times 10^{-6}$ | $4.367\times 10^{-6}$ | $3.209\times 10^{11}$ | $2.258\times 10^6$ | $-0.02771$ | $-15.234$ | $8.201\times 10^{-4}$ |

Asymptotically, `source` diverges as $4.896478\times 10^6\,\epsilon^{-2}$, while `local_shift` converges to $2.258096\times 10^6$ (matching analytic leading coefficients to $1.09\times 10^{-5}$ and $1.64\times 10^{-5}$ at $\epsilon=1/256$). However, all three $\kappa\neq 0$ candidates violate ordinary probability positivity via `N4` Eq. (8.59).

![Scaled 6th moment and reflection Gram minimum eigenvalues](data/boundary.png)

<a id="bench"></a>
## 3. Unified Benchmark of Five Representative Vertices ($L=5$)

Data: [benchmark_vertices.csv](data/benchmark_vertices.csv) · [gram_vertices.csv](data/gram_vertices.csv)

| Candidate | First Degree | Detecting Block | Min Eigenvalue | Negativity Threshold | First Normal | Detected |
|---|---:|---|---:|---:|---|---:|
| `time4` $(\partial_0 u)^4$ | 2 | $Q_{22}$ | $-0.104159$ | $5.75\times 10^{-10}$ | $e_0$ | 4/4 |
| `time2` $u^2(\partial_0 u)^2$ | 2 | $Q_{22}$ | $-0.000770318$ | $7.23\times 10^{-11}$ | $e_0$ | 4/4 |
| `cubic` $u[(\partial_0 u)^2 - (\nabla u)^2/3]$ | 2 | $Q_{11}, Q_{12}, Q_{22}$ | $-36.4054$ | $3.41\times 10^{-7}$ | $e_0$ | 4/4 |
| `E1` continuous Gaussian mixture | None | — | — | — | — | 0/4 |
| `N4_KL` single-field continuous KL | 2 | $Q_{22}$ | $-0.310562$ | $4.17\times 10^{-10}$ | $e_0$ | 4/4 |

<a id="run"></a>
## Reproducibility and Error Control

```bash
cd 05-addenda
python3 -m pip install -r requirements.txt
python3 -I -B verify.py
python3 -B code/run.py replay
python3 -I -B verify.py replay
```

`verify.py` re-diagonalizes all 116 reflection Gram matrices at 85-digit precision (`mpmath`), cross-checks 20 entries via independent 4D polar quadrature (max relative difference $\le 1.70\times 10^{-12}$), and verifies 24 time-boundary moments and 24 six-state Gram matrices.
