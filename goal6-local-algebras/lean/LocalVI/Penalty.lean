import LocalVI.Exterior
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! The penalized test of Part VI. The upper-bound parameter is chosen before
the arbitrary exterior contraction. The optimization is over the whole commutant. -/
noncomputable section
namespace LocalVI.Penalty
open LocalVI.Exterior
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

theorem quadratic {a c z t : ℝ} (h : c^2 < t) :
    (a+c*z)^2 - t*z^2 ≤ t/(t-c^2)*a^2 := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (by linarith : 0 < t-c^2)]
  nlinarith only [sq_nonneg (a*c-(t-c^2)*z)]

theorem small_error (a c : ℝ) {ε : ℝ} (hε : 0 < ε) :
    ∃ t : ℝ, 1 ≤ t ∧ ∀ z : ℝ, (a+c*z)^2 - t*z^2 ≤ a^2+ε := by
  refine ⟨1+c^2+(a*c)^2/ε, ?_, ?_⟩
  · exact le_add_of_le_of_nonneg (le_add_of_nonneg_right (sq_nonneg c)) (by positivity)
  · intro z
    have h : c^2 < 1+c^2+(a*c)^2/ε := by
      have : 0 ≤ (a*c)^2/ε := by positivity
      linarith
    apply (quadratic h).trans
    rw [div_mul_eq_mul_div, div_le_iff₀ (sub_pos.mpr h)]
    have he : (a*c)^2 / ε * ε = (a*c)^2 := div_mul_cancel₀ _ hε.ne'
    linarith only [he, hε]

variable (M : StarSubalgebra ℂ (Op H)) (Ω ξ : H)
def upper : Set ℝ := {u | ∃ t : ℝ, 1 ≤ t ∧ ∀ b : Op H,
  exterior M b → ‖b‖ ≤ 1 → ‖b ξ‖^2 - t*‖b Ω‖^2 ≤ u}

theorem excess_lower {u : ℝ} (h : u ∈ upper M Ω ξ) :
    ‖missed M Ω ξ‖^2 ≤ u := by
  obtain ⟨t, _, he⟩ := h
  simpa only [missed_vacuum, norm_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow, mul_zero, sub_zero] using he _ (missed_exterior M Ω) (missed_contractive M Ω)

theorem excess_upper (a : Op H) (ha : a ∈ M) {ε : ℝ} (hε : 0 < ε) :
    ‖ξ - a Ω‖^2 + ε ∈ upper M Ω ξ := by
  obtain ⟨t, ht, hub⟩ := small_error ‖ξ-a Ω‖ ‖a‖ hε
  refine ⟨t,ht,?_⟩
  intro b hb hn
  have hu : ‖b ξ‖ ≤ ‖ξ-a Ω‖ + ‖a‖*‖b Ω‖ := by
    calc
      ‖b ξ‖ ≤ ‖b ξ - b (a Ω)‖ + ‖b (a Ω)‖ := norm_le_norm_sub_add _ _
      _ = ‖b (ξ - a Ω)‖ + ‖a (b Ω)‖ := by rw [map_sub, hb a ha]
      _ ≤ _ := add_le_add ((b.le_opNorm _).trans
        (by simpa using mul_le_mul_of_nonneg_right hn (norm_nonneg (ξ-a Ω)))) (a.le_opNorm _)
  exact (sub_le_sub (pow_le_pow_left₀ (norm_nonneg _) hu 2) le_rfl).trans (hub _)

theorem penalized_exact :
    IsGLB (upper M Ω ξ) (‖missed M Ω ξ‖^2) := by
  refine ⟨fun u hu => excess_lower M Ω ξ hu, ?_⟩
  intro s hs
  have hcl : IsClosed {v : H | s ≤ ‖ξ-v‖^2} := isClosed_le continuous_const (by fun_prop)
  have hin : (orbit M Ω : Set H) ⊆ {v : H | s ≤ ‖ξ-v‖^2} := by
    rintro _ ⟨a, ha, rfl⟩
    change s ≤ ‖ξ - a Ω‖^2
    apply le_of_forall_pos_le_add
    intro ε hε
    exact hs (excess_upper M Ω ξ a ha hε)
  rw [missed, Submodule.starProjection_orthogonal_val]
  exact closure_minimal hin hcl ((space M Ω).starProjection_apply_mem ξ)

end LocalVI.Penalty
