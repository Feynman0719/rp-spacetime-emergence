import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace LetterVI.Radial

/-! Low-momentum coefficients, finite errors, and the directional derivative test. -/
section

theorem ratio {s d : ℝ} (hs : 0 < s) (hd : 0 < d) :
    (d^4/(8*s*(s+2))) / (d^2/(2*s))^2 = s/(2*(s+2)) := by
  field_simp
  norm_num

theorem identify {s : ℝ} (hs : 0 < s) :
    4*(s/(2*(s+2))) / (1-2*(s/(2*(s+2)))) = s := by
  have h : 0 < 1-2*(s/(2*(s+2))) := by
    field_simp
    linarith
  field_simp
  ring

theorem increasing {s t : ℝ} (hs : 0 < s) (h : s < t) :
    s/(2*(s+2)) < t/(2*(t+2)) := by
  have ht : 0 < t := lt_trans hs h
  field_simp
  linarith

theorem recover_distance {s : ℝ} (hs : 0 < s) (d : ℝ) :
    2*s*(d^2/(2*s)) = d^2 := by field_simp

theorem derivative {z : ℝ} (hz : 0 ≤ z) :
    (3*(1+4*z)/35) / (6*((1+2*z)/5)^2) =
      5/14*(1+4*z)/(1+2*z)^2 := by
  field_simp
  ring

theorem deficit {z : ℝ} (hz : 0 ≤ z) :
    5/14-5/14*(1+4*z)/(1+2*z)^2 = 5/14*(4*z^2)/(1+2*z)^2 := by
  field_simp
  ring

theorem matching {z : ℝ} (hz : 0 ≤ z) :
    5/14*(1+4*z)/(1+2*z)^2 = 5/14 ↔ z = 0 := by
  constructor
  · intro e
    by_contra ne
    have h : 0 < 5/14-5/14*(1+4*z)/(1+2*z)^2 := by
      rw [deficit hz]
      positivity
    rw [e, sub_self] at h
    exact (lt_irrefl _) h
  · rintro rfl
    norm_num

theorem perpendicular {x : ℝ} (e : 5/14*(1+4*x^2)/(1+2*x^2)^2 = 5/14) : x=0 :=
  sq_eq_zero_iff.mp ((matching (sq_nonneg x)).mp e)

theorem eliminate (A B h : ℝ) :
    let x := A*h^2-B*h^4
    let y := A*(2*h)^2-B*(2*h)^4
    16*x-y = 12*h^2*A ∧ 4*x-y = 12*h^4*B := by
  dsimp
  constructor <;> ring

theorem sample_bounds {h C η x y : ℝ} (hp : 0 < h)
    (e : |x| ≤ C*h^6+η) (f : |y| ≤ C*(2*h)^6+η) :
    |(16*x-y)/(12*h^2)| ≤ (80*C*h^4+17*η/h^2)/12 ∧
    |(4*x-y)/(12*h^4)| ≤ (68*C*h^2+5*η/h^4)/12 := by
  rw [abs_le] at e f
  constructor
  · rw [abs_le]
    constructor <;> field_simp <;> linarith only [e.1,e.2,f.1,f.2]
  · rw [abs_le]
    constructor <;> field_simp <;> linarith only [e.1,e.2,f.1,f.2]
end

end LetterVI.Radial
