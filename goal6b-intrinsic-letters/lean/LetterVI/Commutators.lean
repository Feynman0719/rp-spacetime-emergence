import LetterVI.Perturbation
import Mathlib.Tactic.Ring
import Mathlib.Topology.MetricSpace.Isometry

namespace LetterVI.Commutators

/-! Commutators as lower bounds for algebra distance and stability of nonzero tests. -/
variable {A : Type*} [NormedRing A]

theorem lower_witness (y z b : A) (h : z*b = b*z) (hb : ‖b‖ ≤ 1) :
    ‖y*b-b*y‖ ≤ 2*‖y-z‖ := by
  have eq : y*b-b*y = (y-z)*b - b*(y-z) := by rw [sub_mul, mul_sub, h]; abel
  rw [eq, two_mul]
  exact (norm_sub_le _ _).trans (add_le_add
    ((norm_mul_le _ _).trans (mul_le_of_le_one_right (norm_nonneg _) hb))
    ((norm_mul_le _ _).trans (mul_le_of_le_one_left (norm_nonneg _) hb)))

theorem limit_witness (y z : A) (b : ℕ → A) (h : ∀ j, z*b j = b j*z)
    (hb : ∀ j, ‖b j‖ ≤ 1) (f : ℕ → ℝ) (hf : ∀ j, f j ≤ ‖y*b j-b j*y‖)
    (r : ℝ) (ht : Filter.Tendsto f Filter.atTop (nhds r)) : r/2 ≤ ‖y-z‖ := by
  have h' : r ≤ 2*‖y-z‖ := le_of_tendsto ht
    (Filter.Eventually.of_forall fun j => (hf j).trans (lower_witness y z (b j) (h j) (hb j)))
  linarith

theorem two_products {a b a' b' : A}
    (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) (ha' : ‖a'‖ ≤ 1) (hb' : ‖b'‖ ≤ 1) :
    ‖(a*b-b*a)-(a'*b'-b'*a')‖ ≤ 2*(‖a-a'‖+‖b-b'‖) := by
  have e : (a*b-b*a)-(a'*b'-b'*a') = (a*b-a'*b')-(b*a-b'*a') := by abel
  rw [e]
  apply (norm_sub_le _ _).trans
  exact (add_le_add (Perturbation.pair_error ha hb')
    (Perturbation.pair_error hb ha')).trans (le_of_eq (by ring))

theorem strict_persists {a b a' b' : A}
    (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) (ha' : ‖a'‖ ≤ 1) (hb' : ‖b'‖ ≤ 1)
    (e : 2*(‖a-a'‖+‖b-b'‖) < ‖a*b-b*a‖) : a'*b' ≠ b'*a' := by
  intro h
  have t := two_products ha hb ha' hb'
  rw [h, sub_self, sub_zero] at t
  exact (not_le.mpr e) t

theorem invariant_radius {X : Type*} [PseudoMetricSpace X]
    (F : X → X) (iso : Isometry F) (x y : X) (fix : F y = y)
    (far : 1 ≤ dist x (F x)) : 1/2 ≤ dist x y := by
  have r := dist_triangle x y (F x)
  have eq : dist y (F x) = dist x y := by rw [dist_comm, ← fix, iso.dist_eq, fix]
  rw [eq] at r
  linarith

end LetterVI.Commutators
