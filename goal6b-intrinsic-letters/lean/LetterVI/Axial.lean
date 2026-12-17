import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Module
import LetterVI.Corners

namespace LetterVI.Axial

/-! Two projections, a binary block projection, and three equally spaced samples. -/
open Matrix LetterVI.Corners

section
variable {A : Type*} [Ring A]

def delta (p r : A) := p+r-p*r-r*p

theorem swap_delta (p r : A) : delta p r = delta r p := by unfold delta; abel

theorem square (p r : A) (hp : p*p=p) (hr : r*r=r) :
    (p-r)*(p-r) = delta p r := by
  rw [sub_mul, mul_sub, mul_sub, hp, hr, delta]
  abel

theorem left (p r : A) (hp : p*p = p) :
    p*delta p r = p - p*r*p := by
  rw [delta, mul_sub, mul_sub, mul_add, ← mul_assoc, hp, ← mul_assoc]
  abel

theorem right (p r : A) (hp : p*p = p) :
    delta p r*p = p - p*r*p := by
  rw [delta, sub_mul, sub_mul, add_mul, mul_assoc r, hp]
  abel

theorem central (p r : A) (hp : p*p=p) (hr : r*r=r) :
    p*delta p r = delta p r*p ∧ r*delta p r = delta p r*r := by
  constructor
  · rw [left p r hp, right p r hp]
  · rw [swap_delta, left r p hr, right r p hr]

theorem short_word [Algebra ℂ A] (p r : A) (hp : p*p=p)
    {c : ℂ} (h : delta p r = c • (1 : A)) : p*r*p = (1-c) • p := by
  have e := left p r hp
  rw [h, mul_smul_comm, mul_one] at e
  rw [sub_smul, one_smul, e]
  abel

variable [StarRing A]

def block (a b y : A) : Matrix (Fin 2) (Fin 2) A :=
  !![1-a, star y; y, b]

theorem self_adjoint (a b y : A) (ha : star a = a) (hb : star b = b) :
    star (block a b y) = block a b y := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.star_apply, block, ha, hb]

theorem idempotent (a b y : A) (ha : star a = a) (hb : star b = b)
    (t : y*a=b*y) (fa : star y*y = a-a*a) (fb : y*star y = b-b*b) :
    block a b y * block a b y = block a b y := by
  have s := congrArg star t
  simp only [star_mul, ha, hb] at s
  have e : (1-a)*(1-a)+star y*y = 1-a := by rw [fa]; noncomm_ring
  have f : (1-a)*star y+star y*b = star y := by
    rw [sub_mul, one_mul, s]; abel
  have g : y*(1-a)+b*y = y := by rw [mul_sub, mul_one, t]; abel
  have h : y*star y+b*b = b := by rw [fb]; abel
  unfold block
  rw [Matrix.mul_fin_two, e, f, g, h]

theorem polar_read (w v k p : A)
    (start : star w*w=p) (v0 : p*v=v) (k0 : p*k=k) (v1 : star v*v=p) :
    star v*(star w*(w*v*k)) = k := by
  rw [← mul_assoc (star w), ← mul_assoc (star w), start, v0, ← mul_assoc, v1, k0]
end

section
variable {A : Type*} [Ring A] [Algebra ℂ A]

theorem zero_sum (a b : A) {z w : ℂ} (h : 1+z+w = 0) :
    a+b + (z • a + w • b) + (w • a + z • b) = 0 := by
  calc
    _ = (1+z+w) • a + (1+z+w) • b := by module
    _ = 0 := by rw [h, zero_smul, zero_add, zero_smul]

theorem sample_both (a b : A) {z w : ℂ}
    (h : 1+z+w = 0) (hz : z*z = w) (hw : w*w = z) (hi : z*w = 1) :
    let x := z • a + w • b
    let y := w • a + z • b
    (a+b+w • x+z • y = (3:ℂ) • a) ∧ (a+b+z • x+w • y = (3:ℂ) • b) := by
  have eq := character (0 : A) a b h hz hw hi
  have eq' := character (0 : A) b a h hz hw hi
  dsimp
  simp only [zero_add] at eq eq'
  constructor
  · rw [add_right_comm]; exact eq
  · rw [add_comm a b, add_comm (z • a), add_comm (w • a)]; exact eq'
end

theorem mod_three {q n : ℕ} (h : q*n=2) :
    q%3 ≠ 0 ∧ (2*q)%3 ≠ 0 ∧ q%3 ≠ (2*q)%3 := by
  have hn : 0 < n := Nat.pos_of_ne_zero (by rintro rfl; simp at h)
  have hq : 0 < q := Nat.pos_of_ne_zero (by rintro rfl; simp at h)
  have le : q ≤ 2 := by nlinarith
  omega

end LetterVI.Axial
