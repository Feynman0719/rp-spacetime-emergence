import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith

namespace LetterVI.Locality

/-! From the reach inequalities to generation and scale tests. -/

open Submodule
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

theorem column_inclusion (A B : Set E) (h : A ⊆ B) :
    (span ℂ A).topologicalClosure ≤ (span ℂ B).topologicalClosure := by
  have s := span_mono (R := ℂ) h
  intro x hx
  exact closure_mono (show (span ℂ A : Set E) ⊆ (span ℂ B : Set E) from s) hx

theorem detected_total (A B : Set E) (inc : A ⊆ B)
    (total : (span ℂ A).topologicalClosure = ⊤) :
    (span ℂ B).topologicalClosure = ⊤ := by
  apply top_unique
  exact total ▸ column_inclusion A B inc

theorem exhausted {A B : Set E} (ld : ∀ x ∈ A, x ∈ (span ℂ B).topologicalClosure)
    (total : (span ℂ A).topologicalClosure = ⊤) :
    (span ℂ B).topologicalClosure = ⊤ := by
  have s : span ℂ A ≤ (span ℂ B).topologicalClosure := span_le.mpr ld
  have t := Submodule.topologicalClosure_minimal (span ℂ A) s (span ℂ B).isClosed_topologicalClosure
  exact top_unique (total ▸ t)

theorem hidden_subspace (A : Set E) (F : Submodule ℂ E) (closed : IsClosed (F : Set E))
    (inc : A ⊆ F) (miss : F ≠ ⊤) : (span ℂ A).topologicalClosure ≠ ⊤ := by
  intro h
  have t := Submodule.topologicalClosure_minimal (span ℂ A) (span_le.mpr inc) closed
  exact miss (top_unique (h ▸ t))

variable {X : Type*}

theorem saturate (small localCost : X → ℝ) (s : Set X)
    (low : ∀ x ∈ s, small x ≤ localCost x)
    (high : ∀ x ∈ s, localCost x ≤ 2*small x) :
    (∀ r : ℝ, 0 < r → ∃ x ∈ s, small x < r) ↔
    (∀ r : ℝ, 0 < r → ∃ x ∈ s, localCost x < r) := by
  constructor
  · intro h r hr
    obtain ⟨x,hx,he⟩ := h (r/2) (by linarith)
    exact ⟨x,hx,by linarith only [high x hx, he]⟩
  · intro h r hr
    obtain ⟨x,hx,he⟩ := h r hr
    exact ⟨x,hx,lt_of_le_of_lt (low x hx) he⟩

theorem finite_reach (small localCost : X → ℝ → Prop) (x : X)
    (forward : ∀ r, 0 < r → localCost x r → small x r)
    (backward : ∀ r, 0 < r → small x r → localCost x (2*r)) :
    (∃ r, 0 < r ∧ small x r) ↔ ∃ r, 0 < r ∧ localCost x r := by
  constructor
  · rintro ⟨r,hr,h⟩
    exact ⟨2*r,by linarith,backward r hr h⟩
  · rintro ⟨r,hr,h⟩
    exact ⟨r,hr,forward r hr h⟩

end LetterVI.Locality
