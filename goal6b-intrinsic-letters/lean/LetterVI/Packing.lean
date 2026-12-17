import LetterVI.Perturbation
import Mathlib.Tactic.Ring

namespace LetterVI.Packing

/-! Decoding the one- and two-step blocks of the single letter. -/
open LetterVI.Perturbation

section
variable {A : Type*} [Ring A] [StarRing A]

theorem isolate (p q L D : A)
    (up : p*L*q = 0) (down : p*star L*q = 0) (back : p*star D*q = 0) :
    p*(L+star L+D+star D)*q = p*D*q := by
  simp only [mul_add, add_mul, up, down, back, zero_add, add_zero]

theorem recover (l r p q x : A) (hl : star l * l = p) (hr : star r * r = q)
    (support : p*x*q = x) : star l * (l*x*star r) * r = x := by
  calc
    _ = (star l*l)*x*(star r*r) := by simp only [mul_assoc]
    _ = _ := by rw [hl, hr, support]

theorem exact_read (a b p q L D l r x : A)
    (up : a*L*b = 0) (down : a*star L*b = 0) (back : a*star D*b = 0)
    (data : a*D*b = l*x*star r)
    (hl : star l * l = p) (hr : star r * r = q) (support : p*x*q = x) :
    star l * (a*(L+star L+D+star D)*b) * r = x := by
  rw [isolate a b L D up down back, data, recover l r p q x hl hr support]

theorem sector_mask (k n : ℕ) (d : 2*k < n) (j : ℕ) (hj : j ≤ 2*k) :
    j ≠ n ∧ j ≠ n+2 := by omega
end

section
variable {A : Type*} [NormedRing A] [StarRing A] [NormedStarGroup A]

theorem read_error {l r x l' r' x' : A} {ε : ℝ} {m n : ℕ}
    (hl : ‖l‖ ≤ 1) (hr : ‖r'‖ ≤ 1) (hx : ‖x‖ ≤ 1) (hx' : ‖x'‖ ≤ 1)
    (dl : ‖l-l'‖ ≤ m * (4*ε)) (dr : ‖r-r'‖ ≤ n * (4*ε))
    (dx : ‖x-x'‖ ≤ 4*ε) :
    ‖star l*x*r-star l'*x'*r'‖ ≤ 4*ε*(1+(m:ℝ)+n) := by
  have h := triple_error (z := r) (a := star l')
    (show ‖star l‖ ≤ 1 by simpa using hl) hx hx' hr
  rw [← star_sub, norm_star] at h
  apply h.trans
  apply (add_le_add (add_le_add dl dx) dr).trans
  exact le_of_eq (by ring)
end

end LetterVI.Packing
