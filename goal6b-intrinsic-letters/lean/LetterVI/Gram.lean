import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.Normed.Operator.LinearIsometry

namespace LetterVI.Gram

/-! Equality of the Gram kernels of two total families gives an actual unitary.
We take the closed span of their pairs in the normed product, with its maximum norm. -/
open Submodule
open scoped InnerProductSpace

variable {ι H F : Type*}
variable [NormedAddCommGroup H] [InnerProductSpace ℂ H]
variable [NormedAddCommGroup F] [InnerProductSpace ℂ F]

def pairs (x : ι → H) (y : ι → F) := Set.range fun i => (x i, y i)

theorem pair_inner (x : ι → H) (y : ι → F)
    (gram : ∀ i j, ⟪x i,x j⟫_ℂ = ⟪y i,y j⟫_ℂ)
    (a b : H × F) (ha : a ∈ span ℂ (pairs x y)) (hb : b ∈ span ℂ (pairs x y)) :
    ⟪a.1,b.1⟫_ℂ = ⟪a.2,b.2⟫_ℂ := by
  induction ha using Submodule.span_induction with
  | mem u hu =>
    obtain ⟨i,rfl⟩ := hu
    induction hb using Submodule.span_induction with
    | mem v hv =>
      obtain ⟨j,rfl⟩ := hv
      exact gram i j
    | zero => simp
    | add a b _ _ ih jh => simp only [Prod.fst_add, Prod.snd_add, inner_add_right, ih, jh]
    | smul c a _ ih => simp only [Prod.smul_fst, Prod.smul_snd, inner_smul_right, ih]
  | zero => simp
  | add a b _ _ ih jh => simp only [Prod.fst_add, Prod.snd_add, inner_add_left, ih, jh]
  | smul c a _ ih => simp only [Prod.smul_fst, Prod.smul_snd, inner_smul_left, ih]

theorem pair_norm (x : ι → H) (y : ι → F)
    (gram : ∀ i j, ⟪x i,x j⟫_ℂ = ⟪y i,y j⟫_ℂ)
    {a : H × F} (ha : a ∈ (span ℂ (pairs x y)).topologicalClosure) :
    ‖a.1‖ = ‖a.2‖ := by
  have hc : IsClosed {v : H × F | ‖v.1‖ = ‖v.2‖} :=
    isClosed_eq continuous_fst.norm continuous_snd.norm
  refine closure_minimal ?_ hc ha
  intro b hb
  change ‖b.1‖ = ‖b.2‖
  rw [norm_eq_sqrt_re_inner (𝕜 := ℂ) b.1, norm_eq_sqrt_re_inner (𝕜 := ℂ) b.2,
    pair_inner x y gram b b hb hb]

theorem onto {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
    (p : E →ₗᵢ[ℂ] H) (x : ι → H) (dense : Dense (↑(span ℂ (Set.range x)) : Set H))
    (gen : ∀ i, x i ∈ Set.range p) : Function.Surjective p := by
  have s : span ℂ (Set.range x) ≤ LinearMap.range p.toLinearMap := by
    apply span_le.mpr
    rintro _ ⟨i,rfl⟩
    exact gen i
  have eq : IsClosed (Set.range p) := p.isometry.isClosedEmbedding.isClosed_range
  intro a
  exact closure_minimal (show (span ℂ (Set.range x) : Set H) ⊆ Set.range p from s) eq (dense a)

theorem unitary_of_gram [CompleteSpace H] [CompleteSpace F] (x : ι → H) (y : ι → F)
    (hx : Dense (↑(span ℂ (Set.range x)) : Set H))
    (hy : Dense (↑(span ℂ (Set.range y)) : Set F))
    (gram : ∀ i j, ⟪x i,x j⟫_ℂ = ⟪y i,y j⟫_ℂ) :
    ∃ U : H ≃ₗᵢ[ℂ] F, ∀ i, U (x i) = y i := by
  let S := (span ℂ (pairs x y)).topologicalClosure
  let instclosed : IsClosed (↑S : Set (H × F)) := (span ℂ (pairs x y)).isClosed_topologicalClosure
  let p : S →ₗᵢ[ℂ] H := ⟨(LinearMap.fst ℂ H F).comp S.subtype, by
    intro a
    change ‖a.val.1‖ = ‖a.val‖
    rw [Prod.norm_def, pair_norm x y gram a.property, max_self]⟩
  let q : S →ₗᵢ[ℂ] F := ⟨(LinearMap.snd ℂ H F).comp S.subtype, by
    intro a
    change ‖a.val.2‖ = ‖a.val‖
    rw [Prod.norm_def, pair_norm x y gram a.property, max_self]⟩
  let v : ι → S := fun i => ⟨(x i,y i), (span ℂ (pairs x y)).le_topologicalClosure
      (subset_span (show (x i,y i) ∈ pairs x y from ⟨i,rfl⟩))⟩
  let e := LinearIsometryEquiv.ofSurjective p (onto p x hx fun i => ⟨v i,rfl⟩)
  let f := LinearIsometryEquiv.ofSurjective q (onto q y hy fun i => ⟨v i,rfl⟩)
  refine ⟨e.symm.trans f, fun i => ?_⟩
  change f (e.symm (e (v i))) = f (v i)
  rw [e.symm_apply_apply]

theorem dense_matrix (x : ι → H) (hx : Dense (↑(span ℂ (Set.range x)) : Set H))
    (A B : H →L[ℂ] H) (h : ∀ i j, ⟪x i,A (x j)⟫_ℂ = ⟪x i,B (x j)⟫_ℂ) :
    A = B := by
  apply ContinuousLinearMap.ext_on hx
  rintro _ ⟨j,rfl⟩
  have e : innerSL ℂ (A (x j)) = innerSL ℂ (B (x j)) := by
    apply ContinuousLinearMap.ext_on hx
    rintro _ ⟨i,rfl⟩
    rw [innerSL_apply_apply, innerSL_apply_apply, ← inner_conj_symm,
      ← inner_conj_symm (B (x j)) (x i), h]
  apply ext_inner_left ℂ
  intro z
  rw [← inner_conj_symm, ← inner_conj_symm z (B (x j)), ← innerSL_apply_apply, e,
    innerSL_apply_apply]

theorem intertwine (x : ι → H) (y : ι → F) (U : H ≃ₗᵢ[ℂ] F)
    (hx : Dense (↑(span ℂ (Set.range x)) : Set H)) (hU : ∀ i, U (x i) = y i)
    (A : H →L[ℂ] H) (B : F →L[ℂ] F)
    (h : ∀ i j, ⟪x i,A (x j)⟫_ℂ = ⟪y i,B (y j)⟫_ℂ) :
    ∀ v, U (A v) = B (U v) := by
  let C := U.symm.toContinuousLinearEquiv.toContinuousLinearMap.comp
      (B.comp U.toContinuousLinearEquiv.toContinuousLinearMap)
  have t : A = C := by
    apply dense_matrix x hx
    intro i j
    change ⟪x i,A (x j)⟫_ℂ = ⟪x i,U.symm (B (U (x j)))⟫_ℂ
    rw [← U.inner_map_map (x i) (U.symm (B (U (x j)))), U.apply_symm_apply, hU, hU, h]
  intro v
  rw [t]
  exact U.apply_symm_apply _

end LetterVI.Gram
