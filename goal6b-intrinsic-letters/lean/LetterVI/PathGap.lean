import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Normed.Operator.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace LetterVI.PathGap

/-! The exact path estimate used in the source gap after optimizing the gauge.
Labels begin at zero. A path of n edges has n+1 layers. -/
open Real
noncomputable section

def mass (t : ℕ → ℝ) (n : ℕ) := 2 * (∑ i ∈ Finset.range (n+1), t i ^ 2) - t 0 ^ 2
def edges (t : ℕ → ℝ) (n : ℕ) := ∑ i ∈ Finset.range n, 2 * (t i - t (i+1)) ^ 2
def ratio (d : ℕ → ℝ) (j : ℕ) := 2*(1 - d (j+1)/d j)

theorem pair {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (x y : ℝ) :
    2*(1-b/a)*x^2 + 2*(1-a/b)*y^2 ≤ 2*(x-y)^2 := by
  field_simp
  nlinarith [sq_nonneg (b*x-a*y)]

theorem recurrence {a b c r : ℝ} (hb : 0 < b) (h : a+c = 2*b*r) :
    2*(1-a/b)+2*(1-c/b) = 2*(2-2*r) := by
  field_simp
  linarith

theorem partial_bound (t d : ℕ → ℝ) (r : ℝ) (n : ℕ)
    (init : ratio d 0 = 2-2*r) (pos : ∀ j ≤ n, 0 < d j)
    (rec' : ∀ j < n, d j + d (j+2) = 2*d (j+1)*r) :
    (2-2*r) * mass t n ≤ edges t n + ratio d n * t n ^ 2 := by
  induction n with
  | zero => simp [edges,mass,init]; linarith
  | succ n ih =>
    have e := ih (fun j hj => pos j (by omega)) (fun j hj => rec' j (by omega))
    have p := pair (pos n (by omega)) (pos (n+1) le_rfl) (t n) (t (n+1))
    have m := recurrence (pos (n+1) le_rfl) (rec' n (by omega))
    change 2*(1-d n/d (n+1))+ratio d (n+1) = 2*(2-2*r) at m
    change ratio d n*t n ^2 + 2*(1-d n/d (n+1))*t (n+1)^2 ≤ _ at p
    have g := congrArg (fun z : ℝ => z * t (n+1)^2) m
    have a : edges t (n+1) = edges t n + 2 * (t n - t (n+1)) ^ 2 := by
      rw [edges,Finset.sum_range_succ]; rfl
    have b : mass t (n+1) = mass t n + 2 * t (n+1) ^ 2 := by
      rw [mass, Finset.sum_range_succ, mass]; ring
    rw [a,b]
    linarith only [e,p,g]

def profile (θ : ℝ) (j : ℕ) := cos (j*θ)

theorem positive_profile (n j : ℕ) (h : j ≤ n)
    {θ : ℝ} (hp : 0 < θ) (ht : (2*n+1 : ℝ)*θ = π) :
    0 < profile θ j := by
  apply cos_pos_of_mem_Ioo
  have le := mul_le_mul_of_nonneg_right (show (j:ℝ) ≤ n by exact_mod_cast h) hp.le
  have bound := mul_nonneg (show 0 ≤ (j:ℝ) by positivity) hp.le
  constructor <;> linarith [pi_pos]

theorem step (θ : ℝ) (j : ℕ) :
    profile θ j + profile θ (j+2) = 2*profile θ (j+1)*cos θ := by
  unfold profile
  push_cast
  rw [show (j:ℝ)*θ = (j+1)*θ-θ by ring, show ((j:ℝ)+2)*θ = (j+1)*θ+θ by ring,
    cos_sub, cos_add]
  ring

theorem end_ratio (n : ℕ) {θ : ℝ} (hp : 0 < θ) (ht : (2*n+1 : ℝ)*θ = π) :
    ratio (profile θ) n = 4 := by
  have a := positive_profile n n le_rfl hp ht
  have h : profile θ (n+1) = -profile θ n := by
    unfold profile
    rw [Nat.cast_add, Nat.cast_one, show ((n:ℝ)+1)*θ = π - n*θ by linarith, cos_pi_sub]
  rw [ratio,h,neg_div,div_self (ne_of_gt a)]
  norm_num

theorem path_gap (t : ℕ → ℝ) (n : ℕ) :
    (2*sin (π/(4*n+2 : ℝ)))^2 * mass t n ≤ edges t n + 4*t n^2 := by
  let θ := π/(2*n+1 : ℝ)
  have hp : 0 < θ := by unfold θ; positivity
  have ht : (2*n+1 : ℝ)*θ = π := by
    unfold θ
    exact mul_div_cancel₀ π (by positivity)
  have first : ratio (profile θ) 0 = 2-2*cos θ := by
    simp [ratio,profile]; ring
  have p := partial_bound t (profile θ) (cos θ) n first
    (fun j hj => positive_profile n j hj hp ht) (fun j _ => step θ j)
  rw [end_ratio n hp ht] at p
  have mid : θ = 2 * (π/(4*n+2 : ℝ)) := by
    unfold θ
    field_simp
    ring
  have r : (2*sin (π/(4*n+2 : ℝ)))^2 = 2-2*cos θ := by
    rw [mid, cos_two_mul']
    nlinarith [sin_sq_add_cos_sq (π/(4*n+2 : ℝ))]
  rw [r]
  exact p

theorem residual_bound (t : ℕ → ℝ) (n : ℕ) (e : ℝ) (ep : 0 ≤ e)
    (unit : mass t n = 1) (cost : edges t n + 4*t n^2 ≤ e^2) :
    2*sin (π/(4*n+2 : ℝ)) ≤ e := by
  have p := (path_gap t n).trans cost
  rw [unit, mul_one] at p
  exact le_of_sq_le_sq p ep

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
local notation "Op" => E →L[ℂ] E

theorem gauge_gap (A B : Op) (x : E) (U : E ≃ₗᵢ[ℂ] E)
    (h : ‖x‖ = 1) (fixed : A x = x) (r : ℝ) (e : r ≤ ‖B (U.symm x) - U.symm x‖)
    (C : Op) (hc : C x = U (B (U.symm x))) : r ≤ ‖C-A‖ := by
  have q := (C-A).le_opNorm x
  rw [sub_apply,hc,fixed,h,mul_one] at q
  rw [← U.norm_map, map_sub,U.apply_symm_apply] at e
  exact e.trans q

end

end LetterVI.PathGap
