import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

namespace LetterVI.Boost

/-! Algebra of one boost step and the reach comparison. -/
open Real

theorem invert_time (p l k c b : ℝ) (hc : c ≠ 1) :
    ((c*p+b*l+k)+(c*p-b*l+k)-2*(p+k))/(2*(c-1)) = p := by
  field_simp [sub_ne_zero.mpr hc]
  ring

theorem invert_space (p l k c b : ℝ) (hb : b ≠ 0) :
    ((c*p+b*l+k)-(c*p-b*l+k))/(2*b) = l := by
  field_simp
  ring

theorem recover_internal (p k : ℝ) :
    ((p+k) + (p-k))/2 = p ∧ (p+k)-((p+k)+(p-k))/2 = k := by
  constructor <;> ring

theorem time_back (r t x : ℝ) :
    cosh r*(cosh r*t+sinh r*x) - sinh r*(sinh r*t+cosh r*x) = t := by
  linear_combination t * Real.cosh_sq_sub_sinh_sq r

theorem space_back (r t x : ℝ) :
    cosh r*(sinh r*t+cosh r*x) - sinh r*(cosh r*t+sinh r*x) = x := by
  linear_combination x * Real.cosh_sq_sub_sinh_sq r

theorem null_scaling (r t x : ℝ) :
    (cosh r*t+sinh r*x)+(sinh r*t+cosh r*x) = exp r*(t+x) := by
  rw [← cosh_add_sinh]
  ring

theorem factor_two (r : ℝ) : exp |r| ≤ 2*cosh r := by
  rw [cosh_eq]
  rcases le_total 0 r with hr | hr
  · rw [abs_of_nonneg hr]
    linarith [exp_pos (-r)]
  · rw [abs_of_nonpos hr]
    linarith [exp_pos r]

theorem radius_comparison {v R r : ℝ} (h : v ≤ exp |r| * R) (hR : 0 ≤ R) :
    v/cosh r ≤ 2*R := by
  rw [div_le_iff₀ (cosh_pos r)]
  exact (h.trans (mul_le_mul_of_nonneg_right (factor_two r) hR)).trans (le_of_eq (by ring))

theorem transverse {r t u v : ℝ} :
    cosh r*(u/cosh r + (sinh r/cosh r)*v + t) =
      u + (cosh r*t+sinh r*v) := by
  have hc := (cosh_pos r).ne'
  field_simp
  ring

theorem speed {v y : ℝ} (hv : 0 ≤ v) (hy : 0 ≤ y) (hy' : y ≤ 1) :
    y ≤ (v+y)/(1+v*y) := by
  have h : 0 ≤ v*y := mul_nonneg hv hy
  rw [le_div_iff₀ (by linarith)]
  nlinarith [mul_nonneg hv (show 0 ≤ 1-y^2 by nlinarith)]

theorem signed_witness {k p e δ c d y : ℝ} (he : 0 < e) (hd : 0 ≤ d)
    (hk : k ≤ δ*e) (hv : y*e ≤ p) (hc : c-d*y+δ < 0) : k+c*e-d*p < 0 := by
  nlinarith [mul_neg_of_neg_of_pos hc he, mul_le_mul_of_nonneg_left hv hd]

end LetterVI.Boost
