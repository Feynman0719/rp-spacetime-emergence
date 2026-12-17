import LocalVI.Modes
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

/-! Finite steps in the wedge direction test. The geometry of the real
spaces, smooth group averages and the Fourier argument are analytical inputs. -/
noncomputable section
namespace LocalVI.Directions
open Module

/-- Four wedge inequalities in four coordinates either have a common
recession vector with all four values one, or a nonzero common edge vector. -/
theorem four_forms (L : (Fin 4 → ℝ) →ₗ[ℝ] (Fin 4 → ℝ)) :
    (∃ x, L x = fun _ => 1) ∨ ∃ x, L x = 0 ∧ x ≠ 0 := by
  by_cases hi : Function.Injective L
  · exact Or.inl (LinearMap.injective_iff_surjective.mp hi (fun _ => 1))
  · rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot'] at hi
    push Not at hi
    exact Or.inr hi

/-- Any list of fewer than three spatial linear forms leaves a direction. -/
theorem common_edge {n : ℕ} (hn : n < 3)
    (L : (Fin 3 → ℝ) →ₗ[ℝ] (Fin n → ℝ)) : ∃ x, L x = 0 ∧ x ≠ 0 := by
  by_contra! h
  have h' := LinearMap.finrank_le_finrank_of_injective
    (LinearMap.ker_eq_bot.mp (LinearMap.ker_eq_bot'.mpr h))
  rw [finrank_pi, finrank_pi, Fintype.card_fin, Fintype.card_fin] at h'
  exact hn.not_ge h'

/-- The first-order rotation block of the six-boost differential. -/
theorem rotation_block (b c d e : ℝ) :
    Matrix.det !![-b, d, 0; -c, 0, d; 0, -c, e] = c*d*(e-b) := by
  rw [Matrix.det_fin_three]
  simp
  ring

/-- Time damping bounds the modulus of both shifted strip multipliers. -/
theorem damping {h R β c s : ℝ} (hh : 0 ≤ h) (hR : 0 ≤ R)
    (hstrip : R * |s| ≤ β*c) :
    -β*c*h + R*s*h ≤ 0 ∧ -β*c*h - R*s*h ≤ 0 := by
  have hu := mul_le_mul_of_nonneg_right
    ((mul_le_mul_of_nonneg_left (le_abs_self s) hR).trans hstrip) hh
  have hl := mul_le_mul_of_nonneg_right
    ((mul_le_mul_of_nonneg_left (neg_le_abs s) hR).trans hstrip) hh
  constructor <;> linarith

/-- Balance a cost of two derivatives per Casimir against an arbitrary
Taylor approximation order. Here r is the energy cutoff. -/
theorem balance {δ r x A B : ℝ} (hd : 0 < δ) (hr : r = δ^18) (k : ℕ)
    (bound : x ≤ A*δ^(18*k) + B*r^(2*k)/δ^(18*k)) :
    x ≤ (A+B)*r^k := by
  have hp : δ^(18*k) = r^k := by rw [pow_mul, hr]
  have hrk : 0 < r^k := by rw [hr]; positivity
  rw [hp, Nat.mul_comm 2 k, pow_mul, pow_two, ← mul_assoc,
      mul_div_cancel_right₀ _ hrk.ne', ← add_mul] at bound
  exact bound

/-- Multiplication by the modulus of the momentum in the positive measure. -/
theorem weighted_mass {x μ r A : ℝ} (hr : 0 < r) (hx : 0 ≤ x) (k : ℕ)
    (flat : x ≤ A*r^k) (weight : μ ≤ r*x^2) :
    μ ≤ A^2*r^(2*k+1) := by
  have h := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hx flat 2) hr.le
  apply weight.trans
  rw [mul_pow] at h
  rw [pow_succ r (2*k), Nat.mul_comm 2 k, pow_mul]
  exact h.trans_eq (by ring)

/-- A nonnegative analytic density with a first nonzero Taylor term gives
a power lower bound on small balls. It cannot have every power upper bound. -/
theorem no_first_power (mass : ℝ → ℝ)
    (flat : ∀ n : ℕ, ∃ A δ : ℝ, 0 ≤ A ∧ 0 < δ ∧
      ∀ r : ℝ, 0 < r → r ≤ δ → mass r ≤ A*r^n) (k : ℕ)
    {c R : ℝ} (hc : 0 < c) (hR : 0 < R)
    (lower : ∀ r : ℝ, 0 < r → r ≤ R → c*r^k ≤ mass r) : False := by
  obtain ⟨A,δ,hA,hδ,upper⟩ := flat (k+1)
  let r := min (min δ R) (c/(A+1))
  have h : 0 < r := by unfold r; positivity
  have h1 : r ≤ min δ R := min_le_left _ _
  have h2 : r*(A+1) ≤ c := (le_div_iff₀ (by positivity : 0 < A+1)).mp (min_le_right _ _)
  have h3 := (lower r h (h1.trans (min_le_right _ _))).trans
    (upper r h (h1.trans (min_le_left _ _)))
  rw [pow_succ, mul_comm (r^k), ← mul_assoc] at h3
  have h4 := le_of_mul_le_mul_right h3 (pow_pos h k)
  nlinarith

end LocalVI.Directions
