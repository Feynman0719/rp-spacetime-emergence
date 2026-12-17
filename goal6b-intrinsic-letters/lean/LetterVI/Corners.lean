import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Module
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum

namespace LetterVI.Corners

/-! Three vacuum phases isolate the off-diagonal corner in a complex algebra. -/
noncomputable section
variable {A : Type*} [Ring A] [Algebra ℂ A]

def phase (p : A) (z : ℂ) := (1-p) + z • p

theorem phase_mul {p : A} (hp : p * p = p) (z w : ℂ) :
    phase p z * phase p w = phase p (z*w) := by
  unfold phase
  simp only [add_mul, mul_add, smul_mul_assoc, mul_smul_comm, smul_smul,
    sub_mul, mul_sub, one_mul, mul_one, hp, sub_self, zero_add,
    add_sub_cancel_right, mul_comm w z]

theorem phase_one (p : A) : phase p 1 = 1 := by simp [phase]

theorem phase_inverse {p : A} (hp : p * p = p) {z w : ℂ} (hw : z*w = 1) :
    phase p z * phase p w = 1 := by rw [phase_mul hp, hw, phase_one]

theorem expansion (p x : A) {z w : ℂ} (hw : z*w = 1) :
    phase p z * x * phase p w =
    ((1-p)*x*(1-p) + p*x*p) + w • ((1-p)*x*p) + z • (p*x*(1-p)) := by
  simp only [phase, add_mul, mul_add, smul_mul_assoc, mul_smul_comm,
    smul_add, smul_smul, mul_comm w z, hw, one_smul]
  abel

theorem character (d a b : A) {z w : ℂ}
    (h : 1+z+w = 0) (hz : z*z = w) (hw : w*w = z) (hi : z*w = 1) :
    (d+a+b) + z • (d + w • a + z • b) + w • (d + z • a + w • b)
      = (3:ℂ) • a := by
  have h' : 1+w+z = 0 := by rw [add_right_comm, h]
  simp only [smul_add, smul_smul, hz, hw, hi, show w*z = 1 by rw [mul_comm, hi], one_smul]
  calc
    _ = (1+z+w) • d + (3:ℂ) • a + (1+w+z) • b := by module
    _ = _ := by rw [h, h', zero_smul, zero_smul, zero_add, add_zero]

theorem extraction (p x : A) {z w : ℂ}
    (h : 1+z+w = 0) (hz : z*z = w) (hw : w*w = z) (hi : z*w = 1) :
    x + z • (phase p z * x * phase p w) + w • (phase p w * x * phase p z) =
      (3:ℂ) • ((1-p)*x*p) := by
  rw [expansion p x hi, expansion p x ((mul_comm w z).trans hi)]
  have e := character ((1-p)*x*(1-p) + p*x*p) ((1-p)*x*p) (p*x*(1-p)) h hz hw hi
  have e' : ((1-p)*x*(1-p) + p*x*p) + (1-p)*x*p + p*x*(1-p) = x := by
    noncomm_ring
  rw [e'] at e
  exact e

theorem belongs (M : Submodule ℂ A) {p x : A} {z w : ℂ}
    (h : 1+z+w = 0) (hz : z*z = w) (hw : w*w = z) (hi : z*w = 1)
    (hx : x ∈ M) (hx₁ : phase p z * x * phase p w ∈ M)
    (hx₂ : phase p w * x * phase p z ∈ M) : (1-p)*x*p ∈ M := by
  have t := M.add_mem (M.add_mem hx (M.smul_mem z hx₁)) (M.smul_mem w hx₂)
  rw [extraction p x h hz hw hi] at t
  simpa only [inv_smul_smul₀ (by norm_num : (3:ℂ) ≠ 0)] using M.smul_mem (3:ℂ)⁻¹ t

end

end LetterVI.Corners
