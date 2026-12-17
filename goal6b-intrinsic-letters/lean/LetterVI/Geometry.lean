import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Module
import Mathlib.Tactic.Linarith

namespace LetterVI.Geometry

/-! Geometry of a pair of future and past null boundary normals. -/
open scoped InnerProductSpace

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

theorem sum_difference_orthogonal {u v : H} (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) :
    ⟪u+v,u-v⟫_ℝ = 0 := by
  simp only [inner_add_left, inner_sub_right, real_inner_self_eq_norm_sq, hu, hv,
    real_inner_comm v u]
  ring

theorem split_normal {a b : H} :
    (1/2 : ℝ) • (a+b) + (1/2 : ℝ) • (a-b) = a ∧
    (1/2 : ℝ) • (a+b) - (1/2 : ℝ) • (a-b) = b := by
  constructor <;> module

theorem half_lengths {a b : H} (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) :
    (‖a+b‖/2)^2 + (‖a-b‖/2)^2 = (1:ℝ) := by
  rw [div_pow, div_pow, norm_add_sq_real, norm_sub_sq_real, ha, hb]
  ring

theorem valid_speed {a b : H} (ha : ‖a‖ = 1) (hb : ‖b‖ = 1)
    (hne : a+b ≠ 0) : ‖a-b‖/2 < (1:ℝ) := by
  have hp : 0 < ‖a+b‖ := norm_pos_iff.mpr hne
  nlinarith [half_lengths ha hb, sq_pos_of_pos hp]

theorem unit_transverse (u v : H) (hu : ‖u‖ = 1) (hv : ‖v‖ = 1)
    (ho : ⟪u,v⟫_ℝ = 0) (a b : ℝ) (h : a^2+b^2 = 1) :
    ‖a • u + b • v‖^2 = 1 := by
  rw [norm_add_sq_real, real_inner_smul_left, real_inner_smul_right, ho,
      norm_smul, norm_smul, hu, hv, Real.norm_eq_abs, Real.norm_eq_abs,
      mul_one, mul_one, sq_abs, sq_abs]
  linarith

theorem reconstructed_gram (x y : H) :
    (‖x‖^2+‖y‖^2-‖x-y‖^2)/2 = ⟪x,y⟫_ℝ := by
  rw [norm_sub_sq_real]
  ring

end LetterVI.Geometry
