# Assumptions, Derived Conclusions, and Open Boundaries

[English README](README.md) · [한국어 README](README_KO.md) · [Parts I–V Assumptions](final-I-V/ASSUMPTIONS.md) · [Part VI A Assumptions](goal6-local-algebras/ASSUMPTIONS.md) · [Part VI A External Hypotheses](goal6-local-algebras/EXTERNAL_HYPOTHESES.md) · [Part VI B Assumptions](goal6b-intrinsic-letters/ASSUMPTIONS.md)

## Scope of Parts I–V (`final-I-V` v1.0)

1. **Directly proved finite, algebraic, and analytic steps** (378 proof environments indexed in [PROOF_INDEX.md](final-I-V/PROOF_INDEX.md)).
2. **External infinite-dimensional theorems** cited with exact hypotheses in [ASSUMPTIONS.md](final-I-V/ASSUMPTIONS.md) and [CITATION_CHECK.md](final-I-V/CITATION_CHECK.md) (Tomita–Takesaki, Borchers, Araki–Zsidó, Guido–Longo, de Jeu, Longo–Morinelli–Rehren).
3. **Open boundaries:** Triple-coincidence contact terms for arbitrarily slow logarithmic tails (Part I); observable-only No-Go for relative locality (Part II); pre-modular finite-cut leakage saturation (Part IV).

## Scope of Part VI (`goal6-local-algebras` & `goal6b-intrinsic-letters`)

- **Part VI A:** Starts from the wedge output class `W` of `V.5b`. Establishes that massive Lechner deformations can have identical $(U,\Omega,\{J_W,\Delta_W\}_W)$ yet $B(O)=\mathbb{C}I$ (Thm 2.5), gives a necessary and sufficient unit-cost exterior criterion $J_1$ for bounded nontriviality and joint cyclicity (Thms 3.12–3.13), and recovers spacetime dimension intrinsically ($d_B, d_\omega, d_\Delta=v_\Delta/2=d, d_W$) while showing 4D helicity towers and 6D scalars are unitarily indistinguishable on a single time axis (Thm 11.12).
- **Part VI B:** Proves that bare $(\mathcal{H}, H, \omega)$ cannot determine physical observables (`B1`), and that assuming accessible probe lists satisfying `(L)` plus response-based coordinate reconstruction and modular/boost consistency (`C1`–`C4`, `(RG)`) resolves the `V.5b` circularity conditionally (`B2`–`B3`), while leaving the physical origin of the accessible couplings and 4D interacting existence as explicit primitive/open boundaries.

## Scope of Lean 4 Formalizations (591 Theorems/Lemmas Total)

- **`lean-I-V` (124 theorems) + `goal6-local-algebras/lean` (120 theorems) + `goal6b-intrinsic-letters/lean` (324 theorems) + `goal7-boost-relaxation/lean` (23 supporting lemmas):** All 591 declarations compile with `-DautoImplicit=false -DwarningAsError=true` and depend only on `[propext, Classical.choice, Quot.sound]`.
- Infinite-dimensional von Neumann / Tomita–Takesaki / spectral / analytic continuation arguments remain paper proofs, with external Tier 3 contracts explicitly isolated in [Tier3Interfaces.lean](lean-I-V/LeanIV/Tier3Interfaces.lean).
