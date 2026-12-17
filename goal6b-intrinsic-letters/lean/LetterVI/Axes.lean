import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace LetterVI.Axes

/-! The wait-time ratio, its zero set, and the six-mode example. -/
open Complex
noncomputable section

def ratio (t b : ℝ) : ℂ := (⟨2,-(t+b)⟩ : ℂ) / ⟨2,-(t-b)⟩

theorem ratio_formula (t b : ℝ) :
    normSq (ratio t b) = (4+(t+b)^2)/(4+(t-b)^2) := by
  rw [ratio, normSq_div, normSq_mk, normSq_mk]
  ring

theorem flat_iff (t b : ℝ) : normSq (ratio t b) = 1 ↔ t*b = 0 := by
  have hp : 0 < 4 + (t-b)^2 := by positivity
  rw [ratio_formula, div_eq_one_iff_eq hp.ne']
  constructor <;> intro h <;> nlinarith

theorem separates {t b : ℝ} (ht : t ≠ 0) (hb : 0 < b) : normSq (ratio t b) ≠ 1 :=
  fun h => (mul_ne_zero ht hb.ne') ((flat_iff t b).mp h)

theorem separation_increases {t b : ℝ} (ht : 0 < t) (hb : 0 < b) :
    1 < normSq (ratio t b) := by
  rw [ratio_formula, lt_div_iff₀ (by positivity : 0 < 4+(t-b)^2)]
  nlinarith [mul_pos ht hb]

theorem opposite_wait (t b : ℝ) : normSq (ratio t b)*normSq (ratio (-t) b) = 1 := by
  rw [ratio_formula, ratio_formula, show -t + b = -(t-b) by ring,
    show -t - b = -(t+b) by ring, neg_sq, neg_sq]
  have h₁ : 0 < 4+(t-b)^2 := by positivity
  have h₂ : 0 < 4+(t+b)^2 := by positivity
  field_simp

def amplitude (t b : ℝ) (n : ℕ) : ℂ :=
  ((4:ℂ) / ((⟨2,-t⟩ : ℂ)^2 + (b:ℂ)^2))^n

theorem central_example : normSq (amplitude 2 2 2) = 1/25 := by
  rw [amplitude, map_pow, normSq_div, normSq_apply (⟨2,-(2:ℝ)⟩^2 + (↑(2:ℝ):ℂ)^2)]
  norm_num [pow_two, Complex.mul_re, Complex.mul_im]

theorem split_example :
    normSq (amplitude 2 2 2 / ratio 2 2) = 1/125 ∧
    normSq (amplitude 2 2 2 * ratio 2 2) = 1/5 := by
  rw [normSq_div, map_mul, central_example, ratio_formula]
  norm_num

theorem spread_test {η g a b : ℝ} (he : η < g/4) (ha : a ≤ 2*η)
    (hb : g - 2*η ≤ b) : a < g/2 ∧ g/2 < b := by
  constructor <;> linarith

theorem dimension_identity (a j c : ℕ) (h : 2*a+1 ∣ (2*j+1)*c) :
    2*(2*a+1)*((2*j+1)*c/(2*a+1)) = 2*(2*j+1)*c := by
  rw [mul_assoc, Nat.mul_div_cancel' h, ← mul_assoc]

end

end LetterVI.Axes
