import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Tactic.Module

namespace LetterVI.Response

/-! What is visible in the first two commutator orders. -/
open scoped InnerProductSpace
noncomputable section

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
local notation "Op" => H →L[ℂ] H

def bracket (a b : Op) : Op := a * b - b * a

theorem column_blindness (Ω : H) (X Q Z : Op) (h : Q Ω = 0) :
    (X + Q*Z*Q) Ω = X Ω := by
  simp [mul_apply_eq_comp, h]

theorem pairing_blindness (Ω : H) (X Y Q Z W : Op) (h : Q Ω = 0)
    (T : H ≃ₗᵢ[ℂ] H) :
    ⟪(X+Q*Z*Q) Ω,T ((Y+Q*W*Q) Ω)⟫_ℂ = ⟪X Ω,T (Y Ω)⟫_ℂ := by
  rw [column_blindness Ω X Q Z h, column_blindness Ω Y Q W h]

theorem commutator_visible (Ω : H) (X Y Q : Op)
    (h : Q Ω = 0) (hY : Q (Y Ω) = Y Ω) (hc : X * Y = Y * X) (ε : ℂ) :
    bracket (X+ε • Q) Y Ω = ε • Y Ω := by
  unfold bracket
  rw [add_mul, mul_add, hc]
  simp only [add_sub_add_left_eq_sub, smul_mul_assoc, mul_smul_comm, sub_apply,
    smul_apply, mul_apply_eq_comp, hY, h, map_zero, smul_zero, sub_zero]

theorem destroys_commutation (Ω : H) (X Y Q : Op)
    (h : Q Ω = 0) (hY : Q (Y Ω) = Y Ω) (hn : Y Ω ≠ 0)
    (hc : X * Y = Y * X) {ε : ℂ} (he : ε ≠ 0) :
    (X+ε • Q)*Y ≠ Y*(X+ε • Q) := by
  intro e
  have hb := commutator_visible Ω X Y Q h hY hc ε
  rw [bracket, e, sub_self, zero_apply] at hb
  exact (smul_ne_zero he hn) hb.symm

theorem linear_formula (Ω : H) (A B : Op)
    (ha : ∀ v, ⟪Ω,A v⟫_ℂ = ⟪A Ω,v⟫_ℂ)
    (hb : ∀ v, ⟪Ω,B v⟫_ℂ = ⟪B Ω,v⟫_ℂ) :
    (Complex.I * ⟪Ω,bracket A B Ω⟫_ℂ).re = -2 * (⟪A Ω,B Ω⟫_ℂ).im := by
  rw [bracket, sub_apply, mul_apply_eq_comp, mul_apply_eq_comp, inner_sub_right,
    ha, hb, ← inner_conj_symm (B Ω) (A Ω)]
  simp only [Complex.mul_re, Complex.sub_im, Complex.I_re, Complex.I_im, Complex.conj_im,
    zero_mul, one_mul]
  ring

theorem second_formula (Ω : H) (A D : Op)
    (ha : ∀ v, ⟪Ω,A v⟫_ℂ = ⟪A Ω,v⟫_ℂ)
    (hd : ∀ v, ⟪Ω,D v⟫_ℂ = -⟪D Ω,v⟫_ℂ) :
    -(⟪Ω,bracket A D Ω⟫_ℂ).re = -2 * (⟪A Ω,D Ω⟫_ℂ).re := by
  rw [bracket, sub_apply, mul_apply_eq_comp, mul_apply_eq_comp, inner_sub_right,
    ha, hd, ← inner_conj_symm (D Ω) (A Ω)]
  simp only [Complex.sub_re, Complex.neg_re, Complex.conj_re]
  ring

theorem selective_left (X ρ : Op) :
    (1/2 : ℂ) • ((X*ρ+ρ*X) - Complex.I • (Complex.I • (X*ρ-ρ*X))) = X*ρ := by
  rw [smul_smul, Complex.I_mul_I, neg_one_smul]
  module

theorem selective_right (X ρ : Op) :
    (1/2 : ℂ) • ((X*ρ+ρ*X) + Complex.I • (Complex.I • (X*ρ-ρ*X))) = ρ*X := by
  rw [smul_smul, Complex.I_mul_I, neg_one_smul]
  module

end

end LetterVI.Response
