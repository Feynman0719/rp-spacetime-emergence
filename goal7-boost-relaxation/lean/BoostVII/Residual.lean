import Mathlib.Algebra.Group.Commute.Basic
import Mathlib.Algebra.Group.Hom.Defs
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Group
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Analysis.Normed.Group.Basic
import Mathlib.Analysis.Normed.Module.Basic

namespace BoostVII.Residual

variable {G : Type*} [Group G]

theorem equal_actions (d b x : G) (h : d * x * d⁻¹ = b * x * b⁻¹) :
    Commute (d * b⁻¹) (b * x * b⁻¹) := by
  change d * b⁻¹ * (b * x * b⁻¹) = b * x * b⁻¹ * (d * b⁻¹)
  calc
    _ = d * x * d⁻¹ * (d * b⁻¹) := by group
    _ = _ := by rw [h]

theorem cocycle (d b : ℝ → G)
    (hd : ∀ s t, d (s+t) = d s * d t) (hb : ∀ s t, b (s+t) = b s * b t)
    (s t : ℝ) :
    d (s+t) * (b (s+t))⁻¹ =
      (d s * (b s)⁻¹) * (b s * (d t * (b t)⁻¹) * (b s)⁻¹) := by
  rw [hd, hb]
  group

theorem direct_law (d b : ℝ → G)
    (hd : ∀ s t, d (s+t) = d s * d t) (hb : ∀ s t, b (s+t) = b s * b t)
    (hc : ∀ s t, Commute (b s) (d t)) (s t : ℝ) :
    d (s+t) * (b (s+t))⁻¹ = (d s * (b s)⁻¹) * (d t * (b t)⁻¹) := by
  have h : Commute (b s) (b t) := by
    change b s * b t = b t * b s
    rw [← hb, ← hb, add_comm]
  rw [cocycle d b hd hb, ((hc s t).mul_right h.inv_right).eq]
  group

theorem dual (d b : G) (h : Commute d b) :
    d⁻¹ * (b⁻¹)⁻¹ = (d * b⁻¹)⁻¹ := by
  simp only [mul_inv_rev, inv_inv]
  exact h.inv_left.eq

theorem transport (g d b : G) :
    g * d * g⁻¹ * (g * b * g⁻¹)⁻¹ = g * (d * b⁻¹) * g⁻¹ := by group

theorem flip_kills (v : ℝ → G) (g : G) (sum : ∀ s t, v (s+t) = v s * v t)
    (central : ∀ t, Commute g (v t)) (flip : ∀ t, g * v t * g⁻¹ = (v t)⁻¹)
    (t : ℝ) : v t = 1 := by
  have h := flip (t/2)
  rw [(central _).eq, mul_inv_cancel_right] at h
  calc
    _ = v (t/2+t/2) := congrArg v (by ring)
    _ = (v (t/2))⁻¹ * v (t/2) := by rw [sum]; exact congrArg (fun x => x * v (t/2)) h
    _ = 1 := inv_mul_cancel _

theorem product_residual {P G : Type*} [Group P] [Group G] (u m : P →* G)
    (h : ∀ x y, Commute (m x) (u y * (m y)⁻¹)) (x y : P) :
    u (x*y) * (m (x*y))⁻¹ = (u x * (m x)⁻¹) * (u y * (m y)⁻¹) := by
  calc
    _ = (u x * (m x)⁻¹) * (m x * (u y * (m y)⁻¹) * (m x)⁻¹) := by
      rw [map_mul, map_mul]
      group
    _ = _ := by rw [(h _ _).eq, mul_inv_cancel_right]

theorem approximate_minus {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (x y : E) (hx : ‖x‖ = 1) :
    2 ≤ ‖y-x‖ + ‖y+x‖ := by
  have hd : ‖x + x‖ = 2 := by
    rw [← two_smul ℝ x, norm_smul, Real.norm_of_nonneg (by norm_num), hx, mul_one]
  have h := norm_add_le (x-y) (y+x)
  have he : x - y + (y + x) = x + x := by rw [← add_assoc, sub_add_cancel]
  rw [he, norm_sub_rev, hd] at h
  exact h

theorem distance_gap (d : ℝ) (h : d ≤ 2)
    (steps : ∀ ε : ℝ, 0 < ε → 2 ≤ d + ε) : d = 2 := by
  by_contra hne
  have hlt : d < 2 := lt_of_le_of_ne h hne
  have hstep := steps ((2-d)/2) (by linarith)
  linarith

end BoostVII.Residual
