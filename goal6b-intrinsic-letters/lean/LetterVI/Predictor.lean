import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Tactic.Linarith

namespace LetterVI.Predictor

/-! Stability of the real predictor projection, including its squared error. -/
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable (K : Submodule ℝ E) [K.HasOrthogonalProjection]

noncomputable def score (x : E) : ℝ := ‖K.starProjection x‖

theorem score_nonneg (x : E) : 0 ≤ score K x := norm_nonneg _

theorem score_le (x : E) : score K x ≤ ‖x‖ :=
  K.norm_starProjection_apply_le x

theorem score_lipschitz (x y : E) : |score K x - score K y| ≤ ‖x-y‖ := by
  apply le_trans (abs_norm_sub_norm_le _ _)
  rw [← map_sub]
  exact K.norm_starProjection_apply_le _

theorem squared_error (x : E) :
    ‖x - K.starProjection x‖ ^ 2 = ‖x‖ ^ 2 - (score K x) ^ 2 := by
  unfold score
  have h := K.norm_sq_eq_add_norm_sq_starProjection x
  rw [Submodule.starProjection_orthogonal_val] at h
  linarith only [h]

theorem score_mono {A B : Submodule ℝ E} [A.HasOrthogonalProjection]
    [B.HasOrthogonalProjection] (h : A ≤ B) (v : E) : score A v ≤ score B v := by
  have e : A.starProjection (B.starProjection v) = A.starProjection v :=
    DFunLike.congr_fun (Submodule.starProjection_comp_starProjection_of_le h) v
  unfold score
  exact e ▸ A.norm_starProjection_apply_le (B.starProjection v)

theorem comparison {A B : Submodule ℝ E} [A.HasOrthogonalProjection]
    [B.HasOrthogonalProjection] (h : A ≤ K) (h' : K ≤ B) {x y : E}
    {ε : ℝ} (he : ‖x-y‖ ≤ ε) :
    score A x - ε ≤ score K y ∧ score K y ≤ score B x + ε := by
  have d := abs_le.mp ((score_lipschitz K x y).trans he)
  constructor
  · linarith only [d.2, score_mono h x]
  · linarith only [d.1, score_mono h' x]

theorem equal_score_iff (x : E) : score K x = ‖x‖ ↔ x ∈ K :=
  (K.mem_iff_norm_starProjection x).symm

end LetterVI.Predictor
