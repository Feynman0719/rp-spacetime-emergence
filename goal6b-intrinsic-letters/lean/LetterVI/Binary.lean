import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Module

namespace LetterVI.Binary

/-! A single reflection. All operators use coordinates identifying the two summands.
The analytic square root is represented by its commuting relations. -/
open Matrix

section
variable {A : Type*} [Ring A] [StarRing A]

def binary (C D J : A) : Matrix (Fin 2) (Fin 2) A :=
  !![C, D*J; star J*D, -(star J*C*J)]

theorem adjoint (C D J : A) (c : star C = C) (d : star D = D) :
    star (binary C D J) = binary C D J := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [binary, Matrix.star_apply, c, d, mul_assoc]

theorem square (C D J : A) (ju : J*star J = 1) (uj : star J*J = 1)
    (s : C*C+D*D = 1) (cd : C*D = D*C) :
    binary C D J * binary C D J = 1 := by
  have h (x y : A) : x*J*(star J*y) = x*y := by
    rw [mul_assoc, ← mul_assoc J, ju, one_mul]
  have a : C*(D*J) + D*J * -(star J*C*J) = 0 := by
    rw [mul_neg, mul_assoc (star J) C, h, ← mul_assoc, ← mul_assoc, cd, add_neg_cancel]
  have b : star J*D*C + -(star J*C*J)*(star J*D) = 0 := by
    rw [neg_mul, h, mul_assoc, mul_assoc, cd, add_neg_cancel]
  have e : star J*D*(D*J) + -(star J*C*J)* -(star J*C*J) = 1 := by
    rw [neg_mul_neg]
    conv_lhs =>
      rhs
      rhs
      rw [mul_assoc]
    rw [h]
    calc
      _ = star J*(C*C+D*D)*J := by simp only [mul_add, add_mul, mul_assoc]; rw [add_comm]
      _ = 1 := by rw [s, mul_one, uj]
  unfold binary
  rw [Matrix.mul_fin_two, a, b, e, h, s]
  ext i j
  fin_cases i <;> fin_cases j <;> simp

theorem compression (C D J : A) : binary C D J 0 0 = C := rfl

theorem recover_identification (C D J V : A) (h : V*D = 1) :
    V * binary C D J 0 1 = J := by
  change V*(D*J) = J
  rw [← mul_assoc, h, one_mul]

theorem transport_entry (V F : A) (h : star V * V = 1) :
    star V * (V * F * star V) * V = F := by
  rw [mul_assoc V, ← mul_assoc (star V), h, one_mul, mul_assoc, h, mul_one]
end

section
variable {A : Type*} [Ring A] [Algebra ℂ A]

theorem graph_link (x p q L K : A) (xp : q*x*p = 0) (h : q*L*p = L)
    (extra : q*K*p = 0) :
    (2:ℂ) • (q * ((1/2:ℂ) • (x+L)+K) * p) = L := by
  simp only [mul_add, add_mul, mul_smul_comm, smul_mul_assoc, xp, h, extra,
    zero_add, add_zero, smul_smul]
  norm_num

theorem read_parts (f g : A) :
    (1/2:ℂ) • (f+g) + Complex.I • ((-Complex.I/2) • (f-g)) = f := by
  rw [smul_smul, ← mul_div_assoc, mul_neg, Complex.I_mul_I, neg_neg]
  module
end

theorem budget {m w : ℝ} (hm : 0 ≤ m) (gap : m < w) :
    let δ := min w (w-m)/4
    0 < δ ∧ max (2*δ) (m+δ) ≤ w := by
  dsimp
  rw [min_eq_right (by linarith), max_le_iff]
  exact ⟨by linarith,by linarith,by linarith⟩

theorem adjacent {x y m d : ℝ} (pos : 0 ≤ d) (hx : m ≤ x) (hx' : x ≤ m+d)
    (hy : m+d ≤ y) (hy' : y ≤ m+2*d) : |x-y| ≤ 2*d := by
  rw [abs_le]
  constructor <;> linarith

theorem late_address (k a n r : ℕ) (ha : k+1 < a) (hn : a ≤ n) (hr : r ≤ k) :
    r ≠ n ∧ r ≠ n+1 := by omega

end LetterVI.Binary
