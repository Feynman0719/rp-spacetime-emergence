import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Exterior responses of any unital star algebra on a complex Hilbert space.
No assumption of finite dimension, weak closure, or cyclicity. -/
noncomputable section
namespace LocalVI.Exterior
open Submodule
open scoped InnerProductSpace
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
abbrev Op (H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℂ H] := H →L[ℂ] H
variable (M : StarSubalgebra ℂ (Op H)) (Ω ξ : H)

def orbit : Submodule ℂ H where
  carrier := {v | ∃ a ∈ M, a Ω = v}
  zero_mem' := ⟨0, zero_mem M, rfl⟩
  add_mem' := by
    rintro _ _ ⟨a, ha, rfl⟩ ⟨b, hb, rfl⟩
    exact ⟨a + b, add_mem ha hb, rfl⟩
  smul_mem' := by
    rintro c _ ⟨a, ha, rfl⟩
    exact ⟨c • a, M.smul_mem ha c, rfl⟩

abbrev space := (orbit M Ω).topologicalClosure
def exterior (b : Op H) := ∀ a ∈ M, ∀ v, b (a v) = a (b v)
def missed : Op H := (space M Ω)ᗮ.starProjection

theorem stable {v : H} (hv : v ∈ space M Ω) {a : Op H} (ha : a ∈ M) :
    a v ∈ space M Ω := by
  change v ∈ closure (orbit M Ω : Set H) at hv
  change a v ∈ closure (orbit M Ω : Set H)
  apply map_mem_closure a.continuous hv
  rintro _ ⟨b, hb, rfl⟩
  exact ⟨a * b, mul_mem ha hb, rfl⟩

theorem stable_perp {v : H} (hv : v ∈ (space M Ω)ᗮ) {a : Op H} (ha : a ∈ M) :
    a v ∈ (space M Ω)ᗮ := by
  rw [mem_orthogonal] at hv ⊢
  intro w hw
  rw [← ContinuousLinearMap.adjoint_inner_left, ← ContinuousLinearMap.star_eq_adjoint]
  exact hv _ (stable M Ω hw (star_mem ha))

theorem missed_exterior : exterior M (missed M Ω) := by
  intro a ha v
  let K := space M Ω
  have h1 : a (K.starProjection v) ∈ K :=
    stable M Ω (K.starProjection_apply_mem v) ha
  have h2 : a (v - K.starProjection v) ∈ Kᗮ :=
    stable_perp M Ω (sub_starProjection_mem_orthogonal v) ha
  have hp := (K.starProjection_apply_eq_zero_iff).mpr h2
  rw [map_sub, map_sub, starProjection_eq_self_iff.mpr h1, sub_eq_zero] at hp
  unfold missed
  rw [starProjection_orthogonal_val, starProjection_orthogonal_val, map_sub, hp]

theorem missed_vacuum : missed M Ω Ω = 0 := by
  have hΩ : Ω ∈ space M Ω := by
    apply subset_closure (s := (orbit M Ω : Set H))
    exact ⟨1, one_mem M, rfl⟩
  rw [missed, starProjection_orthogonal_val, starProjection_eq_self_iff.mpr hΩ, sub_self]

theorem missed_contractive : ‖missed M Ω‖ ≤ 1 :=
  ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun v => by
    simpa only [one_mul, missed] using (space M Ω)ᗮ.norm_starProjection_apply_le v

/-- An upper threshold at some strictly positive vacuum tolerance. -/
def bounds : Set ℝ := {u | ∃ δ : ℝ, 0 < δ ∧
  ∀ b : Op H, exterior M b → ‖b‖ ≤ 1 → ‖b Ω‖ ≤ δ → ‖b ξ‖ ≤ u}

theorem response_lower {u : ℝ} (hu : u ∈ bounds M Ω ξ) :
    ‖missed M Ω ξ‖ ≤ u := by
  obtain ⟨δ,hδ,h⟩ := hu
  exact h _ (missed_exterior M Ω) (missed_contractive M Ω)
    (by rw [missed_vacuum, norm_zero]; exact hδ.le)

theorem response_upper (a : Op H) (ha : a ∈ M) {ε : ℝ} (hε : 0 < ε) :
    ‖ξ - a Ω‖ + ε ∈ bounds M Ω ξ := by
  have hp : 0 < ‖a‖ + 1 := by positivity
  refine ⟨ε / (‖a‖ + 1), div_pos hε hp, ?_⟩
  intro b hb hbn hbΩ
  have hδ := (le_div_iff₀ hp).mp hbΩ
  calc
    ‖b ξ‖ ≤ ‖b ξ - b (a Ω)‖ + ‖b (a Ω)‖ := norm_le_norm_sub_add _ _
    _ = ‖b (ξ - a Ω)‖ + ‖a (b Ω)‖ := by rw [map_sub, hb a ha]
    _ ≤ ‖ξ - a Ω‖ + ε := by
      apply add_le_add
      · exact (b.le_opNorm _).trans
          (by simpa using mul_le_mul_of_nonneg_right hbn (norm_nonneg (ξ - a Ω)))
      · exact (a.le_opNorm _).trans (by nlinarith [norm_nonneg (b Ω)])

theorem orbit_approx {v : H} (hv : v ∈ space M Ω) {ε : ℝ} (hε : 0 < ε) :
    ∃ a ∈ M, ‖v - a Ω‖ < ε := by
  change v ∈ closure (orbit M Ω : Set H) at hv
  obtain ⟨w, ⟨a, ha, rfl⟩, hw⟩ := Metric.mem_closure_iff.mp hv ε hε
  exact ⟨a, ha, by rwa [← dist_eq_norm]⟩

/-- The exact vector version of the exterior formula, as an infimum of bounds. -/
theorem response_exact : IsGLB (bounds M Ω ξ) ‖missed M Ω ξ‖ := by
  refine ⟨fun u hu => response_lower M Ω ξ hu, ?_⟩
  intro u hu
  apply le_of_forall_pos_le_add
  intro ε hε
  let p := (space M Ω).starProjection ξ
  obtain ⟨a, ha, hv⟩ := orbit_approx M Ω ((space M Ω).starProjection_apply_mem ξ)
    (half_pos hε)
  have h := hu (response_upper M Ω ξ a ha (half_pos hε))
  have ht := norm_sub_le_norm_sub_add_norm_sub ξ p (a Ω)
  rw [missed, starProjection_orthogonal_val]
  change ‖p - a Ω‖ < ε / 2 at hv
  change u ≤ ‖ξ - p‖ + ε
  linarith

/-- Pointwise, vanishing response means membership in the closed orbit. -/
theorem response_zero_iff : (∀ ε : ℝ, 0 < ε → ∃ u ∈ bounds M Ω ξ, u ≤ ε) ↔
    ξ ∈ space M Ω := by
  constructor
  · intro h
    have hz : ‖missed M Ω ξ‖ ≤ 0 := by
      apply le_of_forall_pos_le_add
      intro ε hε
      obtain ⟨u, hu, huε⟩ := h ε hε
      simpa only [zero_add] using (response_lower M Ω ξ hu).trans huε
    have ht := norm_le_zero_iff.mp hz
    rw [missed, starProjection_orthogonal_val, sub_eq_zero] at ht
    exact starProjection_eq_self_iff.mp ht.symm
  · intro h ε hε
    obtain ⟨a, ha, he⟩ := orbit_approx M Ω h (half_pos hε)
    exact ⟨_, response_upper M Ω ξ a ha (half_pos hε), by linarith⟩

/-- Joint criterion. Neither a common approximant nor a common radius is assumed. -/
theorem joint_iff {ι : Type*} (A : ι → StarSubalgebra ℂ (Op H)) :
    (∀ ε : ℝ, 0 < ε → ∃ i, ∃ u ∈ bounds (A i) Ω ξ, u ≤ ε) ↔
    (∀ ε : ℝ, 0 < ε → ∃ i, ∃ a ∈ A i, ‖ξ - a Ω‖ < ε) := by
  constructor
  · intro h ε hε
    obtain ⟨i, u, hu, huε⟩ := h _ (half_pos hε)
    have hd := (response_lower _ _ _ hu).trans huε
    rw [missed, starProjection_orthogonal_val] at hd
    obtain ⟨a, ha, hv⟩ := orbit_approx _ _ ((space (A i) Ω).starProjection_apply_mem ξ)
      (half_pos hε)
    refine ⟨i, a, ha, ?_⟩
    linarith [norm_sub_le_norm_sub_add_norm_sub ξ ((space (A i) Ω).starProjection ξ) (a Ω)]
  · intro h ε hε
    obtain ⟨i, a, ha, hεa⟩ := h _ (half_pos hε)
    exact ⟨i, _, response_upper (A i) Ω ξ a ha (half_pos hε), by linarith⟩

end LocalVI.Exterior
