# Assumptions, Derived Conclusions, and Open Boundaries

[English README](README.md) · [한국어 README](README_KO.md) · [Integrated Assumptions Ledger](final-I-V/ASSUMPTIONS.md) · [Audit Report](final-I-V/AUDIT_REPORT.md) · [Lean 4 Tier 3 Contracts](lean-I-V/LeanIV/Tier3Interfaces.lean) · [Lean 4 Proof Map](lean-I-V/PROOF_MAP.md)

## Scope of the Integrated Edition (`final-I-V` v1.0)

The five-part manuscript establishes conditional chains from observation records and reflection/modular positivity to $O(4)$ Euclidean covariance, $SO^+(1,3)$ Lorentz covariance, spin–statistics phases, and local field approximants, while explicitly separating:

1. **Directly proved finite, algebraic, and analytic steps** (indexed in [PROOF_INDEX.md](final-I-V/PROOF_INDEX.md)).
2. **External infinite-dimensional theorems** cited with exact hypotheses in [ASSUMPTIONS.md](final-I-V/ASSUMPTIONS.md) and [CITATION_CHECK.md](final-I-V/CITATION_CHECK.md) (e.g., Tomita–Takesaki, Borchers, Araki–Zsidó, Guido–Longo, de Jeu, Longo–Morinelli–Rehren).
3. **Open boundaries and counterexamples**:
   - **Triple-coincidence contact boundary (Part I):** Non-coincident 4-point $O(4)$ covariance holds for continuous KL spectra; slow logarithmic tails without UV power decay or 6th-moment time-boundary conditions remain open for triple-coincidence contact terms.
   - **Observable-only No-Go for relative locality (Part II):** Observable modular data $(S, J, \Delta)$ alone do not fix relative locality or spin–statistics twists; conditional bridges require $S_4/S_6$ + continuation (`II.2a`–`II.2b`) or centralizer rigidity $C_G(H)=\{1\}$.
   - **Pre-modular finite cuts (Part IV):** Finite lattice/tensor cuts exhibit critical leakage saturation $\delta_N(t)\to 1$ at fixed $t\neq 0$ and noncommuting limits (`IV.3c`).
   - **Bounded-region nontriviality & intrinsic letter choice (Part V):** `V.5b`–`V.5c` show that unrestricted bounded wedge letters cannot distinguish ordinary scalar nets from the Longo–Morinelli–Rehren infinite-spin net whose bounded double-cone intersections are trivial ($\mathbb{C}I$).

## Scope of the Lean 4 Formalization (`lean-I-V`)

- **Checked (124 theorems):** Selected finite, algebraic, combinatorial, ODE/Grönwall, and Legendre-envelope steps across Common U and Parts I–V, using only `[propext, Classical.choice, Quot.sound]`.
- **Not checked in Lean:** Full manuscript text (523 pp), infinite-dimensional von Neumann / Tomita–Takesaki constructions, and external Tier 3 theorems isolated in [Tier3Interfaces.lean](lean-I-V/LeanIV/Tier3Interfaces.lean) (only `NSV` is instantiated by `LeanIV.verifiedNSV`).
