import Mathlib.Basic.Real.Basic
import Mathlib.Order.Interval.Set.Defs
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

namespace LetterVI.Masks

/-! Order reflection by common third probes and the noncancellation step. -/

variable {Z I : Type*}

/-- Failure of measured inclusion uses a third channel and a common test time. -/
def contained (m : I → I → ℝ → Prop) (i j : I) (t : ℝ) : Prop :=
  ∀ k, k ≠ i → k ≠ j → ∀ s, m i k (s-t) → m j k s

theorem mask_iff (m : I → I → ℝ → Prop) (U : I → ℝ → Set Z)
    (seen : Set Z → Set Z → Prop)
    (mono : ∀ A B C, A ⊆ B → seen A C → seen B C)
    (test : ∀ i k t s, k ≠ i → (m i k (s-t) ↔ seen (U i t) (U k s)))
    (i j : I) (t : ℝ)
    (exterior : ¬ U i t ⊆ U j 0 →
      ∃ k, k ≠ i ∧ k ≠ j ∧ ∃ s, seen (U i t) (U k s) ∧ ¬ seen (U j 0) (U k s)) :
    contained m i j t ↔ U i t ⊆ U j 0 := by
  constructor
  · intro h
    by_contra hn
    obtain ⟨k,hi,hj,s,yes,no⟩ := exterior hn
    have hv := h k hi hj s ((test i k t s hi).mpr yes)
    exact no ((test j k 0 s hj).mp (by simpa using hv))
  · intro sub k hi hj s ht
    have hv := mono _ _ _ sub ((test i k t s hi).mp ht)
    simpa using (test j k 0 s hj).mpr hv

theorem mixed_coefficient {a b c d x y z : ℝ}
    (hx : a*x*y + b*x + c*y + d = 0)
    (hz : a*x*z + b*x + c*z + d = 0)
    (nonzero : a*x+c ≠ 0) : y = z := by
  have h : (a*x+c)*(y-z) = 0 := by linear_combination hx - hz
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left nonzero)

theorem at_most_one_exception {a c x y : ℝ} (ha : a ≠ 0)
    (h : a*x+c = 0) (k : a*y+c = 0) : x = y := by
  apply mul_left_cancel₀ ha
  linarith

theorem finite_threshold {r r' η : ℝ}
    (h : r = 0 ∨ η ≤ |r|) (noise : |r-r'| < η/2) :
    r ≠ 0 ↔ η/2 < |r'| := by
  constructor
  · intro ne
    linarith [h.resolve_left ne, (abs_sub_abs_le_abs_sub r r')]
  · rintro a e
    rw [e, zero_sub, abs_neg] at noise
    linarith

theorem analytic_discard (f : ℝ → ℝ)
    (cont : ∀ a b : ℝ, a < b → (∀ t ∈ Set.Ioo a b, f t = 0) → ∀ t, f t = 0)
    (a b : ℝ) (lt : a < b) (zero : ∀ t ∈ Set.Ioo a b, f t = 0) :
    ¬∃ s, f s ≠ 0 := by
  rintro ⟨s,h⟩
  exact h (cont a b lt zero s)

end LetterVI.Masks
