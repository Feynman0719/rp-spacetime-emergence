import Mathlib.Analysis.Normed.Operator.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Abel

namespace LetterVI.Averages

/-! Finite Schur sums and the averaging error for the unresolved diagonal. -/
noncomputable section
variable {A F : Type*} [Ring A] [Algebra ℂ A] [Fintype F]

def schur (P : F → A) (k : F → F → ℂ) (X : A) : A :=
  ∑ i, ∑ j, k i j • (P i * X * P j)

omit [Algebra ℂ A] in
theorem all_blocks (P : F → A) (h : ∑ i, P i = 1) (X : A) :
    ∑ i, ∑ j, P i * X * P j = X := by
  simp_rw [← Finset.mul_sum, h, mul_one, ← Finset.sum_mul, h, one_mul]

theorem difference (P : F → A) (hp : ∑ i, P i = 1)
    (k : F → F → ℂ) (X : A) :
    schur P (fun i j => 1-k i j) X = X - schur P k X := by
  unfold schur
  simp_rw [sub_smul, one_smul, Finset.sum_sub_distrib, all_blocks P hp]

theorem diagonal_blind (P : F → A) (k : F → F → ℂ) (hk : ∀ i, k i i = 1)
    (X Y : A) (h : ∀ i j, i ≠ j → P i * X * P j = P i * Y * P j) :
    schur P (fun i j => 1-k i j) X = schur P (fun i j => 1-k i j) Y := by
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  by_cases e : i = j
  · subst j
    simp [hk]
  · rw [h i j e]

theorem diagonal_of_difference (P : F → A) (hp : ∑ i, P i = 1)
    (k : F → F → ℂ) (hk : ∀ i, k i i = 1)
    (X Y : A) (h : ∀ i j, i ≠ j → P i * X * P j = P i * Y * P j) :
    schur P k X - schur P k Y = X - Y := by
  have e := diagonal_blind P k hk X Y h
  rw [difference P hp, difference P hp] at e
  calc
    _ = X - Y - ((X - schur P k X) - (Y - schur P k Y)) := by abel
    _ = X - Y := by rw [e, sub_self, sub_zero]

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
local notation "Op" => E →L[ℂ] E

theorem average_bound (X A B Y : Op) (y w : E)
    {δ : ℝ} (h : ‖A-B‖ ≤ δ) :
    ‖((X-B) y + (A y - Y w)) - X y‖ ≤ δ * ‖y‖ + ‖Y‖ * ‖w‖ := by
  have eq : (X-B) y + (A y - Y w) - X y = (A-B) y - Y w := by
    simp only [sub_apply]
    abel
  rw [eq]
  exact (norm_sub_le _ _).trans (add_le_add
    (((A-B).le_opNorm y).trans (mul_le_mul_of_nonneg_right h (norm_nonneg y)))
    (Y.le_opNorm w))

theorem damping_exact (X A Y : Op) (y : E) :
    (X-A) y + (A y - Y 0) = X y := by simp

end

end LetterVI.Averages
