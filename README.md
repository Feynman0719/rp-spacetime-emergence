# Emergence of Spacetime from Quantum States and Reflection Positivity

[한국어 README (README_KO.md)](README_KO.md) · [Integrated Edition PDF (523 pp)](final-I-V/Integrated-I-V.pdf) · [Reading Edition PDF (71 pp)](final-I-V/Reading-I-V.pdf) · [Lean 4 Formalization](lean-I-V/README.md) · [Assumptions & Limits](ASSUMPTIONS_AND_LIMITS.md)

**Core Question:** *Given only observation records and quantum-state positivity, what minimal comparison conditions determine spacetime symmetry ($SO^+(1,3)$, $O(4)$), spatial dimension, spin–statistics, and a local net of observables (AQFT)—and where exactly do those conditions fail?*

This repository contains the **v1.0 integrated five-part research edition** (`final-I-V`) and its **Lean 4 formalization** (`lean-I-V`).

---

## Repository Structure

| Directory | Contents | Verification |
|---|---|---|
| [`final-I-V/`](final-I-V/README.md) | Complete 5-part manuscript (`v1.0`): Reading Edition (71 pp), Integrated Edition (523 pp), 5 separate volumes, LaTeX sources, proof index, assumptions ledger, audit report, and primary-source check | `64/64` SHA-256, `7/7` independent PDF rebuilds |
| [`lean-I-V/`](lean-I-V/README.md) | Lean 4.36.0 + Mathlib formalization of **124 theorems** (34 inherited from Part V + 90 new across Common U, Parts I–V, and Bridge) | `0` `sorry`, `0` custom axioms (`177/177` `#print axioms` reports, `8/8` kernel replays) |

---

## Five-Part Overview (`final-I-V`)

| Part | Volume | Main Results & Exact Boundaries |
|---|---|---|
| **Common U** | [Integrated pp. 2–10](final-I-V/Integrated-I-V.pdf#page=2) | Compactness (`U.2`), C*-algebraic square-root identification (`U.3`), binary operational distance & time composition (`U.4`, `U.4b`), graded extension (`U.5`), contact-term counterexample (`U.5b`), conditional synthesis (`U.6`). |
| **Part I** | [Part-01-I.pdf](final-I-V/Part-01-I.pdf) | Euclidean $B_4$ reflection positivity $\to$ continuous $O(4)$ rotational covariance and common causal cones; KL continuous spectra, non-coincident 4-point covariance, and contact/Carleman boundaries. |
| **Part II** | [Part-02-II.pdf](final-I-V/Part-02-II.pdf) | $B_4$ central sign reduction $32\to 2$ ($\Theta_n^2 = +I$, $\kappa = \pm 1$), exclusion of wrong statistics for free kernels, observable-only No-Go for relative locality, and conditional $S_4/S_6$ · $C_G(H)=\{1\}$ · DHR bridges. |
| **Part III** | [Part-03-III.pdf](final-I-V/Part-03-III.pdf) | Modular emergence from half-sided modular inclusions (HSMI): $d = 1 + \operatorname{rank} R$, $SO^+(1,3)$ covariance, simultaneous hyperplane RP, and local Dirac/Weyl/Proca/Maxwell approximant sequences. |
| **Part IV** | [Part-04-IV.pdf](final-I-V/Part-04-IV.pdf) | Pre-modular limits of finite lattice/tensor-product cuts: critical leakage saturation $\delta_N(t)\to 1$, noncommuting detuned limits, and insufficiency of DPI/SSA/Markov saturation alone. |
| **Part V** | [Part-05-V.pdf](final-I-V/Part-05-V.pdf) | Informational emergence from time-record algebras $\mathcal{M}_a = \{X(t):t>a\}''$ + Paley–Wiener: $\mathrm{III}_1$ proper HSMI without spatial cuts, 3-route complex structure, optimal multidirectional constants ($256/567$, $128/21$), and the Longo–Morinelli–Rehren infinite-spin double-cone obstruction (`V.5c`). |

Key reference documents in `final-I-V/`:
- [PROOF_INDEX.md](final-I-V/PROOF_INDEX.md) — Index of all 378 proof environments and statements
- [ASSUMPTIONS.md](final-I-V/ASSUMPTIONS.md) — Complete assumption and external-input ledger
- [AUDIT_REPORT.md](final-I-V/AUDIT_REPORT.md) — Cross-review integration and consistency audit
- [CITATION_CHECK.md](final-I-V/CITATION_CHECK.md) — Primary-source comparison (de Jeu, Qiu, NSV, Araki–Zsidó, Guido–Longo, LMR)

---

## Lean 4 Formalization (`lean-I-V`)

Built with **Lean 4.36.0** and **Mathlib** (`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`):

- **124 explicitly declared theorems** (`34` inherited from Part V + `90` new across `Common`, `Part1`–`Part5`, and `Bridge`), `0` warnings, `0` errors, `0` `sorry`/`admit`, `0` custom axioms.
- Every audited declaration depends only on `[propext, Classical.choice, Quot.sound]` (or a subset).
- External infinite-dimensional operator-algebraic and analytic theorems (`TT`, `BOR`, `AZ`, `GL`, `LMR`, `DeJeu`, `Stinespring`, `StateDuality`, `Pinsker`) are isolated as typed `structure` contracts in [Tier3Interfaces.lean](lean-I-V/LeanIV/Tier3Interfaces.lean). The non-strict Bang/NSV propagation bound is proved directly and discharged via `LeanIV.verifiedNSV`.
- See [PROOF_MAP.md](lean-I-V/PROOF_MAP.md) for the declaration-by-declaration mapping to `final-I-V` and [lean-verification.log](lean-I-V/lean-verification.log) for the full verification receipt.

### Reproducing the Lean Build

```sh
cd lean-I-V
LEAN_NUM_THREADS=2 lake build
lake env lean -j2 -DwarningAsError=true -DautoImplicit=false qa/AxiomAudit.lean
```
