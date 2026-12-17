import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Abel

namespace LetterVI.Chronology

/-! Reconstruction in one Fourier sector and cancellation at the earliest time. -/

variable {A : Type*} [AddCommGroup A]

def hidden (g : ℝ → ℝ → A) (i j k : ℝ) : A :=
  g (i-j) (k-j) - g (i-k) (j-k)

theorem interchange (g : ℝ → ℝ → A) (i j k : ℝ) :
    hidden g i k j = -hidden g i j k := by simp [hidden]

theorem jacobi (g : ℝ → ℝ → A) (symm : ∀ x y, g x y = g y x) (i j k : ℝ) :
    hidden g i j k + hidden g j k i + hidden g k i j = 0 := by
  unfold hidden
  rw [symm (k-i) (j-i), symm (i-k) (j-k), symm (i-j) (k-j)]
  abel

theorem earliest (g : ℝ → ℝ → A) (support : ∀ x y, x ≤ 0 → g x y = 0)
    {i j k : ℝ} (a : i ≤ j) (b : i ≤ k) : hidden g i j k = 0 := by
  unfold hidden
  rw [support _ _ (sub_nonpos.mpr a), support _ _ (sub_nonpos.mpr b), sub_self]

theorem other_order (g : ℝ → ℝ → A) (support : ∀ x y, y ≤ 0 → g x y = 0)
    {u v : ℝ} (pos : 0 < v) (nz : g u v ≠ 0) : hidden g u 0 v ≠ 0 := by
  simpa only [hidden, sub_zero, support (u-v) (0-v) (sub_nonpos.mpr pos.le)] using nz

def response (a b c d : A) := -a + b + c - d

theorem sector_inverse (x y z : A) (sum : x + y + z = 0) :
    response z (-y) 0 0 = x ∧ response 0 0 0 (-y) = y ∧ response 0 0 z 0 = z := by
  unfold response
  refine ⟨?_, by simp, by simp⟩
  have e : x = -(y+z) := eq_neg_of_add_eq_zero_left (by rw [← add_assoc]; exact sum)
  rw [e]
  abel

theorem sign_chambers {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (ne : p ≠ q) :
    (-p < 0 ∧ 0 < p-q ∧ 0 < q) ∨ (-p < 0 ∧ p-q < 0 ∧ 0 < q) := by
  rcases lt_or_gt_of_ne ne with h | h
  · exact Or.inr ⟨neg_lt_zero.mpr hp, sub_neg.mpr h, hq⟩
  · exact Or.inl ⟨neg_lt_zero.mpr hp, sub_pos.mpr h, hq⟩

end LetterVI.Chronology
