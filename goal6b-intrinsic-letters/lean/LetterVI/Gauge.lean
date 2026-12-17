import Mathlib.Analysis.InnerProductSpace.Projection.Reflection

namespace LetterVI.Gauge

/-! A concrete Hilbert-space gauge, preserving the ground vector and its time. -/
open scoped InnerProductSpace
open Submodule
noncomputable section

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

def flip (Ω : H) : H ≃ₗᵢ[ℂ] H := (ℂ ∙ Ω).reflection

theorem fixes (Ω : H) : flip Ω Ω = Ω :=
  reflection_mem_subspace_eq_self (mem_span_singleton_self Ω)

theorem square (Ω x : H) : flip Ω (flip Ω x) = x :=
  reflection_reflection _ _

theorem centered {Ω x : H} (h : ⟪Ω,x⟫_ℂ = 0) : flip Ω x = -x := by
  simp [flip, reflection_singleton_apply, h]

theorem change_of_frame (U : H ≃ₗᵢ[ℂ] H) (Ω x : H) :
    U (flip Ω x) = flip (U Ω) (U x) := by
  simp [flip, reflection_singleton_apply, U.inner_map_map]

theorem time_invariant (Ω : H) (T : ℝ → H ≃ₗᵢ[ℂ] H) (fix : ∀ t, T t Ω = Ω)
    (t : ℝ) (x : H) : T t (flip Ω x) = flip Ω (T t x) := by
  rw [change_of_frame, fix]

theorem gram (U : H ≃ₗᵢ[ℂ] H) (x y : H) :
    ⟪U x,U y⟫_ℂ = ⟪x,y⟫_ℂ := U.inner_map_map x y

theorem moving_component {Ω x y : H} (h : ⟪Ω,x⟫_ℂ = 0)
    (nz : ⟪y,x⟫_ℂ ≠ 0) : ⟪y,flip Ω x⟫_ℂ ≠ ⟪y,x⟫_ℂ := by
  rw [centered h, inner_neg_right]
  exact neg_ne_self.mpr nz

theorem determined_on_columns {S : Set H}
    (hs : Dense (↑(span ℂ S) : Set H)) (U V : H ≃ₗᵢ[ℂ] H)
    (h : ∀ x ∈ S, U x = V x) : U = V := by
  have e : U.toContinuousLinearEquiv.toContinuousLinearMap =
      V.toContinuousLinearEquiv.toContinuousLinearMap :=
    ContinuousLinearMap.ext_on hs h
  ext x
  exact DFunLike.congr_fun e x

theorem response_unchanged (U : H ≃ₗᵢ[ℂ] H) (A B : H → H) (Ω : H)
    (fix : U Ω = Ω) :
    ⟪U (A (U.symm Ω)),U (B (U.symm Ω))⟫_ℂ = ⟪A Ω,B Ω⟫_ℂ := by
  have e : U.symm Ω = Ω := U.symm_apply_eq.mpr fix.symm
  rw [e, gram]

end

end LetterVI.Gauge
