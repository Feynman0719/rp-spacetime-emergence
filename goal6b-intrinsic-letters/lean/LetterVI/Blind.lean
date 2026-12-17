import LetterVI.Depth
import Mathlib.Analysis.InnerProductSpace.Adjoint

namespace LetterVI.Blind

/-! Exact word records in the proper range of a vacuum-preserving isometry. -/
open LetterVI.Depth
open scoped InnerProductSpace
noncomputable section
variable {H I : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
local notation "Op" => H →L[ℂ] H

def embed (V : Op) (X : I → Op) (i : I) : Op := V * X i * star V

theorem time_transport (V X T : Op) (h : T*V = V*T) :
    T * (V*X*star V) * star T = V * (T*X*star T) * star V := by
  have h' : star V * star T = star T * star V := by simpa using congrArg star h
  simp only [← mul_assoc, h]
  rw [mul_assoc _ (star V) (star T), h', ← mul_assoc]

theorem word_column (V : Op) (hv : star V * V = 1) (X : I → Op) (l : List I) (x : H) :
    run (embed V X) l (V x) = V (run X l x) := by
  induction l with
  | nil => rfl
  | cons i l ih =>
    have back : ∀ z, star V (V z) = z := fun z => DFunLike.congr_fun hv z
    simp only [run, ih, embed, mul_apply_eq_comp, back]

theorem transported_vacuum (V : Op) (hv : star V * V = 1)
    (Ω : H) (fix : V Ω = Ω) (X : I → Op) (l : List I) :
    run (embed V X) l Ω = V (run X l Ω) := by
  simpa only [fix] using word_column V hv X l Ω

theorem same_moments (V : Op) (hv : star V * V = 1)
    (Ω : H) (fix : V Ω = Ω) (X : I → Op) (l : List I) :
    moment (embed V X) Ω l = moment X Ω l := by
  have back : star V Ω = Ω := by
    have e : star V (V Ω) = Ω := DFunLike.congr_fun hv Ω
    rwa [fix] at e
  rw [moment, moment, transported_vacuum V hv Ω fix, ← ContinuousLinearMap.adjoint_inner_left]
  change ⟪star V Ω, _⟫_ℂ = _
  rw [back]

theorem missed_vectors (V : Op) (hv : star V * V = 1)
    (Ω : H) (fix : V Ω = Ω) (X : I → Op) (K : Submodule ℂ H)
    (closed : IsClosed (K : Set H)) (inside : ∀ u, V u ∈ K) (proper : K ≠ ⊤) :
    ¬ Dense (↑(Submodule.span ℂ (Set.range (fun l => run (embed V X) l Ω))) : Set H) := by
  have h : Submodule.span ℂ (Set.range (fun l => run (embed V X) l Ω)) ≤ K := by
    apply Submodule.span_le.mpr
    rintro _ ⟨l,rfl⟩
    change run (embed V X) l Ω ∈ K
    rw [transported_vacuum V hv Ω fix]
    exact inside _
  intro dense
  apply proper
  apply top_unique
  intro x _
  exact closure_minimal (show (↑(Submodule.span ℂ (Set.range (fun l =>
    run (embed V X) l Ω))) : Set H) ⊆ K from h) closed (dense x)

end

end LetterVI.Blind
