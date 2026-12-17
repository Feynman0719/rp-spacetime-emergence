import Mathlib.Algebra.Group.Basic
import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Tactic.NoncommRing

namespace BoostVII.Access

variable {R : Type*} [Ring R]

theorem compress_product (v w x y : R) (h : w*v = 1) :
    (v*x*w)*(v*y*w) = v*(x*y)*w := by
  calc
    _ = v*x*(w*v)*y*w := by noncomm_ring
    _ = _ := by rw [h]; noncomm_ring

theorem compress_words (v w : R) (h : w*v = 1) (xs : List R) :
    (xs.map (fun x => v*x*w)).prod * v = v * xs.prod := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.prod_cons, mul_assoc] at *
    rw [ih, ← mul_assoc w v, h, one_mul]

theorem identical_triples (l a x p r : R) (h : p*r = 0) :
    l*a*(x+p)*r = l*a*x*r := by
  simp only [mul_assoc, add_mul, h, add_zero]

theorem invisible_block (e p : R) (x y z : R) :
    e*x*(y+p)*z*e = e*x*y*z*e ↔ e*x*p*z*e = 0 := by
  simp only [mul_add, add_mul, add_eq_left]

theorem compression_defect (e x : R) (h : e*e=e) :
    e*x*x*e - (e*x*e)*(e*x*e) = e*x*(1-e)*x*e := by
  have h2 : e*x*e*(e*x*e) = e*x*(e*e)*x*e := by noncomm_ring
  rw [h2,h]
  noncomm_ring

end BoostVII.Access
