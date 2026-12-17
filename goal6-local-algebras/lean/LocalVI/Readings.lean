import LocalVI.Exterior
import Mathlib.Tactic.Ring
import Mathlib.Analysis.Real.Sqrt

/-! Real orthogonal responses in Section 7. The two intermediate
    projections need not commute. No dimension cutoff is used. -/
noncomputable section
namespace LocalVI.Readings
open Submodule
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
variable {A B M N : Submodule ℝ H}
variable [A.HasOrthogonalProjection] [B.HasOrthogonalProjection]
variable [M.HasOrthogonalProjection] [N.HasOrthogonalProjection]

def q (K : Submodule ℝ H) [K.HasOrthogonalProjection] (v : H) : ℝ :=
  ‖K.starProjection v‖^2

theorem increment (h : A ≤ B) (v : H) :
    q B v - q A v = ‖B.starProjection v - A.starProjection v‖^2 := by
  have e : A.starProjection (B.starProjection v) = A.starProjection v := by
    rw [← ContinuousLinearMap.comp_apply, starProjection_comp_starProjection_of_le h]
  have t := norm_sq_eq_add_norm_sq_starProjection (B.starProjection v) A
  rw [starProjection_orthogonal_val, e] at t
  unfold q
  linarith

theorem q_mono (h : A ≤ B) (v : H) : q A v ≤ q B v :=
  sub_nonneg.mp ((increment h v).symm ▸ sq_nonneg _ : 0 ≤ q B v - q A v)

theorem order_iff : A ≤ B ↔ ∀ v, q A v ≤ q B v := by
  refine ⟨q_mono, ?_⟩
  intro h v hv
  apply (mem_iff_norm_starProjection B v).mpr
  have e := h v
  unfold q at e
  rw [starProjection_eq_self_iff.mpr hv] at e
  exact le_antisymm (B.norm_starProjection_apply_le v)
    ((sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp e)

theorem bracket (ha : A ≤ M) (hb : M ≤ B) (u v : H) {s t : ℝ}
    (hs : ‖B.starProjection u - A.starProjection u‖ ≤ s)
    (ht : ‖B.starProjection (u-v) - A.starProjection (u-v)‖ ≤ t) :
    |(q M u - q A u) - (q M v - q A v)| ≤ t * (2*s+t) := by
  let f := M.starProjection - A.starProjection
  have bd (x : H) : ‖f x‖ ≤ ‖B.starProjection x - A.starProjection x‖ := by
    apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    change ‖M.starProjection x - A.starProjection x‖^2 ≤ _
    rw [← increment ha, ← increment (ha.trans hb)]
    linarith [q_mono hb x]
  have su := (bd u).trans hs
  have du := (bd (u-v)).trans ht
  rw [map_sub] at du
  have diff := (abs_norm_sub_norm_le (f u) (f v)).trans du
  have sum : ‖f u‖ + ‖f v‖ ≤ 2*s+t := by
    linarith [(abs_sub_le_iff.mp diff).2]
  rw [increment ha, increment ha]
  change |‖f u‖^2 - ‖f v‖^2| ≤ _
  rw [sq_sub_sq, abs_mul, abs_of_nonneg (add_nonneg (norm_nonneg _) (norm_nonneg _))]
  rw [mul_comm t (2*s+t)]
  exact mul_le_mul sum diff (abs_nonneg _) (by linarith [norm_nonneg (f u), norm_nonneg (f v)])

theorem reading_error (ha : A ≤ M) (hb : M ≤ B) (hc : A ≤ N) (hd : N ≤ B)
    (u v : H) {s t : ℝ}
    (hs : ‖B.starProjection u - A.starProjection u‖ ≤ s)
    (ht : ‖B.starProjection (u-v) - A.starProjection (u-v)‖ ≤ t) :
    |(q M u - q N u) - (q M v - q N v)| ≤ 2*t * (2*s+t) := by
  have a := abs_le.mp (bracket ha hb u v hs ht)
  have b := abs_le.mp (bracket hc hd u v hs ht)
  apply abs_le.mpr
  constructor <;> linarith

theorem scale_error {C δ l L : ℝ} (c : 0 ≤ C) (d : 0 ≤ δ) :
    2*(√(4*C*δ)*√l) * (2*(√(4*C*δ)*√L) + √(4*C*δ)*√l) =
    8*C*δ*√l*(2*√L+√l) := by
  have h : (√(4*C*δ))^2 = 4*C*δ := Real.sq_sqrt (by positivity)
  calc
    _ = 2*(√(4*C*δ))^2*√l*(2*√L+√l) := by ring
    _ = _ := by rw [h]; ring

/-- The chosen k+1 gradients separate directions even after small errors. -/
theorem simplex_bound {k : ℕ} (x : Fin k → ℝ) {e : ℝ}
    (he : 0 ≤ e) (h : ∀ i, x i ≤ e) (hl : -(∑ i, x i) ≤ e) (j : Fin k) :
    |x j| ≤ k*e := by
  have kpos : (1:ℝ) ≤ k := by exact_mod_cast (Nat.succ_le_of_lt (Nat.zero_le _ |>.trans_lt j.isLt))
  have H := Finset.sum_le_sum_of_subset_of_nonneg
    (s := {j}) (t := Finset.univ) (f := fun i => e - x i)
    (Finset.singleton_subset_iff.mpr (Finset.mem_univ _))
    (fun i _ _ => sub_nonneg.mpr (h i))
  rw [Finset.sum_singleton, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul] at H
  exact abs_le.mpr ⟨by linarith, (h j).trans (le_mul_of_one_le_left he kpos)⟩

end LocalVI.Readings
