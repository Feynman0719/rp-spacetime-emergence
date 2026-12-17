import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Tactic.Group
import Mathlib.Tactic.Linarith

namespace LetterVI.Central

/-! Commuting residual factors and the two sign tests in clock extraction. -/
variable {G : Type*} [Group G]

theorem central_square (x y : G) (h : x*y⁻¹ = y*x⁻¹) :
    (x*y⁻¹)*(x*y⁻¹) = 1 := by
  calc
    _ = (x*y⁻¹)*(y*x⁻¹) := congrArg (fun z => x*y⁻¹*z) h
    _ = 1 := by group

theorem divisible_two (f : ℝ → G) (sum : ∀ s t, f (s+t) = f s * f t)
    (sq : ∀ t, f t*f t = 1) (t : ℝ) : f t = 1 := by
  calc
    _ = f (t/2+t/2) := congrArg f (by ring)
    _ = _ := by rw [sum, sq]

theorem central_powers (B C V : G) (h : B*V*B⁻¹ = C*V)
    (comm : B*C = C*B) (n : ℕ) :
    B^n*V*(B^n)⁻¹ = C^n*V := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hc := (show Commute B C from comm).pow_right n
    calc
      _ = B*(B^n*V*(B^n)⁻¹)*B⁻¹ := by rw [pow_succ']; group
      _ = B*(C^n*V)*B⁻¹ := by rw [ih]
      _ = C^n*(B*V*B⁻¹) := by rw [← mul_assoc B, hc.eq]; group
      _ = _ := by rw [h, pow_succ, mul_assoc]

theorem residual_group (A V C : ℝ → G)
    (ha : ∀ s t, A (s+t) = A s*A t) (hv : ∀ s t, V (s+t) = V s*V t)
    (eq : ∀ t, A t = C t*V t) (comm : ∀ s t, V s*C t = C t*V s)
    (s t : ℝ) : C (s+t) = C s*C t := by
  apply mul_right_cancel (b := V (s+t))
  rw [← eq, ha, eq s, eq t, hv, mul_assoc (C s), ← mul_assoc (V s), comm]
  simp only [mul_assoc]

theorem time_correction (t z : G) (comm : z*t = t*z) :
    (t*z)*(t*z⁻¹) = t*t := by
  rw [mul_assoc, ← mul_assoc z, comm]
  group

theorem no_affine_drift (k l : ℝ) (h : ∀ n : ℤ, 0 ≤ k + n*l) : l = 0 := by
  rcases lt_trichotomy l 0 with hl | hl | hl
  · obtain ⟨n,hn⟩ := exists_int_gt (k / (-l))
    rw [div_lt_iff₀ (neg_pos.mpr hl)] at hn
    linarith only [h n, hn]
  · exact hl
  · obtain ⟨n,hn⟩ := exists_int_gt (k / l)
    rw [div_lt_iff₀ hl] at hn
    have ht := h (-n)
    rw [Int.cast_neg] at ht
    linarith only [ht,hn]

end LetterVI.Central
