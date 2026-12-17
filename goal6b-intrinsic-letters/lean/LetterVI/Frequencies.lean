import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic.Linarith

namespace LetterVI.Frequencies

/-! Spectral sorting and inversion of the two waiting-time variables. -/
noncomputable section
variable {A : Type*} [AddCommGroup A]

theorem lower_output (p q r : ℝ) (hp : p ≤ q) (hr : 0 < r) :
    p-r ≠ q := by linarith

def coefficient (P : Finset ℝ) (p q : ℝ) (B D : ℝ → A) : A :=
  (∑ r ∈ P, if r = q then B r else 0) -
  ∑ r ∈ P, if p-r = q then D r else 0

theorem upper_coefficient (P : Finset ℝ) (positive : ∀ r ∈ P, 0 < r)
    (p q : ℝ) (hq : q ∈ P) (hp : p ≤ q) (B D : ℝ → A) :
    coefficient P p q B D = B q := by
  have h : (∑ r ∈ P, if p-r = q then D r else 0) = (0:A) := by
    apply Finset.sum_eq_zero
    exact fun r hr => ite_eq_right (lower_output p q r hp (positive r hr))
  simp [coefficient, h, hq]

theorem diagonal_coefficient (P : Finset ℝ) (positive : ∀ r ∈ P, 0 < r)
    (p : ℝ) (hp : p ∈ P) (B D : ℝ → A) : coefficient P p p B D = B p :=
  upper_coefficient P positive p p hp le_rfl B D

variable {F : Type*} [Fintype F] [DecidableEq F]

theorem two_waits (V W C : Matrix F F ℂ) (hinv : W*V = 1) :
    W * (V*C*V.transpose) * W.transpose = C := by
  rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, hinv, Matrix.one_mul,
    Matrix.mul_assoc, ← Matrix.transpose_mul, hinv, Matrix.transpose_one, Matrix.mul_one]

theorem unique_matrix (V W C D : Matrix F F ℂ) (hinv : W*V = 1)
    (e : V*C*V.transpose = V*D*V.transpose) : C = D := by
  calc
    _ = W * (V*C*V.transpose) * W.transpose := (two_waits V W C hinv).symm
    _ = _ := by rw [e, two_waits V W D hinv]

omit [DecidableEq F] in
theorem one_step_error (w v v' : F → ℂ) {κ ε : ℝ}
    (hk : ∑ i, ‖w i‖ ≤ κ) (he : 0 ≤ ε) (hv : ∀ i, ‖v i - v' i‖ ≤ ε) :
    ‖(∑ i, w i * v i) - ∑ i, w i * v' i‖ ≤ κ * ε := by
  rw [← Finset.sum_sub_distrib]
  simp_rw [← mul_sub]
  apply (norm_sum_le _ _).trans
  calc
    _ ≤ ∑ i, ‖w i‖ * ε := Finset.sum_le_sum fun i _ => by
      rw [norm_mul]
      exact mul_le_mul_of_nonneg_left (hv i) (norm_nonneg _)
    _ ≤ _ := by rw [← Finset.sum_mul]; exact mul_le_mul_of_nonneg_right hk he

omit [DecidableEq F] in
theorem two_step_error (w z : F → ℂ) (b b' : F → F → ℂ) {κ ε : ℝ}
    (hw : ∑ i, ‖w i‖ ≤ κ) (hz : ∑ i, ‖z i‖ ≤ κ)
    (he : 0 ≤ ε) (hv : ∀ i j, ‖b i j - b' i j‖ ≤ ε) :
    ‖(∑ i, w i * (∑ j, z j * b i j)) -
      ∑ i, w i * (∑ j, z j * b' i j)‖ ≤ κ ^ 2 * ε := by
  have hk : 0 ≤ κ := (Finset.sum_nonneg fun _ _ => norm_nonneg _).trans hw
  rw [sq, mul_assoc]
  exact one_step_error w _ _ hw (mul_nonneg hk he)
    (fun i => one_step_error z (b i) (b' i) hz he (hv i))
end

end LetterVI.Frequencies
