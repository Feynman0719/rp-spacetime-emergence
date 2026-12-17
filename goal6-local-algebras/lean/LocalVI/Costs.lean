import LocalVI.Readings

/-! Fixed-cost dual bounds and the compressed graph minimum. The proofs
    work on real Hilbert spaces, including the realification of complex ones. -/
noncomputable section
namespace LocalVI.Costs
open Submodule

theorem excess_bound {s t D : ℝ} (hs : 0 ≤ s) (hs1 : s ≤ 1)
    (hd : 0 ≤ D) (hd1 : D ≤ 1) (h : s ≤ D+t) :
    s^2 - t^2 ≤ 2*D-D^2 := by
  by_cases hc : s ≤ D
  · nlinarith only [sq_nonneg t, pow_le_pow_left₀ hs hc 2, mul_nonneg hd (sub_nonneg.mpr hd1)]
  · have hb : s-D ≤ t := by linarith
    have ha := pow_le_pow_left₀ (sub_nonneg.mpr (le_of_not_ge hc)) hb 2
    nlinarith only [ha, mul_nonneg hd (sub_nonneg.mpr hs1)]

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

theorem completed_square (A : H →ₗ[ℝ] H)
    (sym : ∀ x y, inner ℝ (A x) y = inner ℝ x (A y))
    (z w v : H) (hw : z = w + A w) :
    ‖z-v‖^2 + inner ℝ v (A v) =
    inner ℝ z (z-w) + ‖v-w‖^2 + inner ℝ (v-w) (A (v-w)) := by
  subst z
  rw [add_sub_cancel_left, norm_sub_sq_real, norm_add_sq_real,
    norm_sub_sq_real, map_sub]
  simp only [inner_add_left, inner_sub_left, inner_sub_right,
    real_inner_self_eq_norm_sq, sym w v, real_inner_comm v w]
  rw [← sym w v, real_inner_comm v (A w)]
  ring

theorem minimum_dual (A : H →ₗ[ℝ] H)
    (sym : ∀ x y, inner ℝ (A x) y = inner ℝ x (A y))
    (pos : ∀ x, 0 ≤ inner ℝ x (A x)) (z w : H) (hw : z = w + A w) :
    IsLeast {r | ∃ v, r = ‖z-v‖^2 + inner ℝ v (A v)} (inner ℝ z (z-w)) := by
  constructor
  · refine ⟨w, ?_⟩
    simpa using (completed_square A sym z w w hw).symm
  · rintro r ⟨v,rfl⟩
    rw [completed_square A sym z w v hw]
    linarith [sq_nonneg ‖v-w‖, pos (v-w)]

theorem two_squares (x y : H) :
    ‖x-y‖^2 + ‖y‖^2 = ‖x‖^2 / 2 + 2*‖y-(1/2:ℝ) • x‖^2 := by
  rw [norm_sub_sq_real, norm_sub_sq_real, norm_smul, Real.norm_of_nonneg (by norm_num : (0:ℝ) ≤ 1/2),
    real_inner_smul_right, real_inner_comm x y]
  ring

variable {P E : Submodule ℝ H} [P.HasOrthogonalProjection] [E.HasOrthogonalProjection]

theorem graph_lower (h : P ≤ E) (x y : H) (hy : y ∈ E) :
    ‖x-E.starProjection x‖^2 + ‖P.starProjection x‖^2 / 2 ≤
      ‖x-y‖^2 + ‖P.starProjection y‖^2 := by
  have h1 := norm_sq_eq_add_norm_sq_starProjection (x-y) E
  rw [starProjection_orthogonal_val, map_sub, starProjection_eq_self_iff.mpr hy,
    sub_sub_sub_cancel_right] at h1
  have h2 := P.norm_starProjection_apply_le (E.starProjection x-y)
  have eq : P.starProjection (E.starProjection x) = P.starProjection x := by
    rw [← ContinuousLinearMap.comp_apply, starProjection_comp_starProjection_of_le h]
  rw [map_sub, eq] at h2
  have h3 := pow_le_pow_left₀ (norm_nonneg _) h2 2
  linarith only [h1,h3,two_squares (P.starProjection x) (P.starProjection y),
    sq_nonneg ‖P.starProjection y-(1/2:ℝ) • P.starProjection x‖]

theorem graph_minimum (h : P ≤ E) (x : H) :
    IsLeast {r | ∃ y ∈ E, r = ‖x-y‖^2 + ‖P.starProjection y‖^2}
      (‖x-E.starProjection x‖^2 + ‖P.starProjection x‖^2/2) := by
  constructor
  · let y := E.starProjection x - (1/2:ℝ) • P.starProjection x
    have hy : y ∈ E := E.sub_mem (E.starProjection_apply_mem x)
      (E.smul_mem _ (h (P.starProjection_apply_mem x)))
    refine ⟨y,hy,?_⟩
    have eq : P.starProjection (E.starProjection x) = P.starProjection x := by
      rw [← ContinuousLinearMap.comp_apply, starProjection_comp_starProjection_of_le h]
    have h1 := norm_sq_eq_add_norm_sq_starProjection (x-y) E
    rw [starProjection_orthogonal_val, map_sub, starProjection_eq_self_iff.mpr hy,
      sub_sub_sub_cancel_right] at h1
    rw [h1]
    unfold y
    rw [sub_sub_cancel, map_sub, eq, map_smul, starProjection_eq_self_iff.mpr (P.starProjection_apply_mem x)]
    have half : P.starProjection x - (1/2:ℝ) • P.starProjection x = (1/2:ℝ) • P.starProjection x := by
      conv_lhs => lhs; rw [← one_smul ℝ (P.starProjection x)]
      rw [← sub_smul]
      norm_num
    rw [half, norm_smul, Real.norm_of_nonneg (by norm_num : (0:ℝ) ≤ 1/2)]
    ring
  · rintro r ⟨y,hy,rfl⟩
    exact graph_lower h x y hy

end LocalVI.Costs
