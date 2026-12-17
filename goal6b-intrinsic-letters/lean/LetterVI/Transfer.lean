import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace LetterVI.Transfer

/-! Quantitative estimates for repeated compact time smoothing. -/
open Real

theorem box_half {d p : ℝ} (hd : 2 ≤ d*p) : 1/(d*p) ≤ 1/2 := by
  rw [div_le_iff₀ (by linarith)]
  linarith

theorem dyadic_width (j : ℕ) {s : ℝ} (hs : 2^j ≤ s) :
    2 ≤ (2/(2:ℝ)^j)*s := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
  linarith

theorem iteration (r : ℕ → ℝ) (step : ∀ i, r (i+1) ≤ (1/2)*r i) (n : ℕ) :
    r n ≤ (1/2 : ℝ)^n*r 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    exact (step n).trans ((mul_le_mul_of_nonneg_left ih (by norm_num : (0:ℝ) ≤ 1/2)).trans
      (le_of_eq (by rw [pow_succ', mul_assoc])))

theorem convert_weight (n : ℕ) {F : ℝ} (h : F ≤ n*log 2) :
    (1/2 : ℝ)^n ≤ exp (-F) := by
  calc
    _ = exp (-(n * log 2)) := by
      rw [exp_neg, exp_nat_mul, exp_log (by norm_num : (0:ℝ) < 2), one_div, inv_pow]
    _ ≤ _ := exp_le_exp.mpr (neg_le_neg h)

theorem box_budget (m : ℕ) {r : ℕ → ℝ} (step : ∀ i, r (i+1) ≤ (1/2)*r i)
    (positive : 0 ≤ r 0) {F : ℝ} (h : F ≤ m*log 2) : r m ≤ exp (-F)*r 0 :=
  (iteration r step m).trans (mul_le_mul_of_nonneg_right (convert_weight m h) positive)

theorem logarithm_budget {w F : ℝ} (hw : 0 < w) :
    log w ≤ exp F * w - F := by
  have h := log_le_sub_one_of_pos (mul_pos (exp_pos F) hw)
  rw [log_mul (exp_pos F).ne' hw.ne', log_exp] at h
  linarith

theorem dyadic_lower {j : ℕ} {a b : ℝ} (h : a ≤ b) :
    a / (2:ℝ)^(j+2) ≤ b / (2:ℝ)^(j+2) := by
  exact div_le_div_of_nonneg_right h (by positivity)

end LetterVI.Transfer
