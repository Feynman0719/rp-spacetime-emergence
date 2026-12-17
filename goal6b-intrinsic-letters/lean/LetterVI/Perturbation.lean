import Mathlib.Analysis.Normed.Ring.Basic
import Mathlib.Analysis.CStarAlgebra.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Abel

namespace LetterVI.Perturbation

/-! Error propagation for finite operator words and transported letters. -/
variable {A : Type*} [NormedRing A]

theorem pair_error {x y u v : A} (hx : ‖x‖ ≤ 1) (hv : ‖v‖ ≤ 1) :
    ‖x*y-u*v‖ ≤ ‖x-u‖ + ‖y-v‖ := by
  have eq : x*y-u*v = (x-u)*v+x*(y-v) := by rw [sub_mul, mul_sub]; abel
  rw [eq]
  apply (norm_add_le _ _).trans
  apply add_le_add
  · exact (norm_mul_le _ _).trans (mul_le_of_le_one_right (norm_nonneg _) hv)
  · exact (norm_mul_le _ _).trans (mul_le_of_le_one_left (norm_nonneg _) hx)

theorem triple_error {x y z a b c : A}
    (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1) (hb : ‖b‖ ≤ 1) (hc : ‖c‖ ≤ 1) :
    ‖x*y*z-a*b*c‖ ≤ ‖x-a‖ + ‖y-b‖ + ‖z-c‖ := by
  have hxy := (norm_mul_le x y).trans ((mul_le_of_le_one_right (norm_nonneg _) hy).trans hx)
  exact (pair_error hxy hc).trans (add_le_add (pair_error hx hb) le_rfl)

theorem conjugation_error {x y a b : A} [StarRing A] [NormedStarGroup A]
    (hx : ‖x‖ ≤ 1) (ha : ‖a‖ ≤ 1) (hy : ‖y‖ ≤ 1) (hb : ‖b‖ ≤ 1) :
    ‖x*a*star x-y*b*star y‖ ≤ ‖a-b‖ + 2*‖x-y‖ := by
  have e := triple_error (z := star x) (a := y) hx ha hb (show ‖star y‖ ≤ 1 by simpa using hy)
  rw [← star_sub, norm_star] at e
  linarith only [e]

variable [NormOneClass A]

theorem product_bound (l : List A) (hl : ∀ x ∈ l, ‖x‖ ≤ 1) :
    ‖l.prod‖ ≤ 1 := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    rw [List.prod_cons]
    exact (norm_mul_le _ _).trans ((mul_le_of_le_one_right (norm_nonneg _)
      (ih fun y h => hl y (List.mem_cons_of_mem x h))).trans (hl x List.mem_cons_self))

theorem word_error {ι : Type*} (l : List ι) (f g : ι → A)
    (hf : ∀ i, ‖f i‖ ≤ 1) (hg : ∀ i, ‖g i‖ ≤ 1) :
    ‖(l.map f).prod - (l.map g).prod‖ ≤ (l.map (fun i => ‖f i - g i‖)).sum := by
  induction l with
  | nil => simp
  | cons i l ih =>
    simp only [List.map_cons, List.prod_cons, List.sum_cons]
    have h : ‖(l.map g).prod‖ ≤ 1 := by
      apply product_bound
      intro b hb
      obtain ⟨j,_,rfl⟩ := List.mem_map.mp hb
      exact hg j
    exact (pair_error (hf i) h).trans (add_le_add le_rfl ih)

theorem ground_ratio {g δ x : ℝ} (gap : δ < g) (y : (g-δ)*x ≤ δ) :
    x ≤ δ/(g-δ) := by
  rw [le_div_iff₀ (sub_pos.mpr gap), mul_comm]
  exact y

theorem phase_choice {c : ℝ} (h : 0 ≤ c) (h' : c ≤ 1) : 2-2*c ≤ 2*(1-c^2) := by
  nlinarith

end LetterVI.Perturbation
