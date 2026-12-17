import LetterVI.Reference
import Mathlib.Tactic.NoncommRing

namespace LetterVI.Spectral

/-! Uniform readout, finite-order obstructions and the finite pulse formula. -/
open LetterVI.Depth LetterVI.Reference LetterVI.Response
open scoped InnerProductSpace
noncomputable section
variable {H I J : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
local notation "Op" => H →L[ℂ] H

theorem contraction {D : I → Op} (h : ∀ i, ‖D i‖ ≤ 1) (v : H) (l : List I) :
    ‖run D l v‖ ≤ ‖v‖ := by
  induction l with
  | nil => exact le_rfl
  | cons i l ih =>
    rw [run]
    exact ((D i).le_of_opNorm_le (h i) _).trans (by simpa)

theorem mixed {D : I → Op} {P : J → Op} (d : ∀ i, ‖D i‖ ≤ 1) (p : ∀ j, ‖P j‖ ≤ 1) :
    ∀ a, ‖inputs D P a‖ ≤ 1 := by
  rintro (i|j)
  · exact d i
  · exact p j

theorem short_column (D : I → Op) (P : J → Op) (Ω : H) (k : ℕ) (ε : ℝ)
    (d : ∀ i, ‖D i‖ ≤ 1) (p : ∀ j, ‖P j‖ ≤ 1)
    (h : ∀ (j : J) (r : List I), r.length ≤ k → ‖P j (run D r Ω)‖ ≤ ε)
    (l : List (I ⊕ J)) (len : l.length ≤ k+1) :
    (∃ r : List I, r.length = l.length ∧ run (inputs D P) l Ω = run D r Ω ∧
      run (inputs D (0 : J → Op)) l Ω = run D r Ω) ∨
    (‖run (inputs D P) l Ω‖ ≤ ε ∧ run (inputs D (0 : J → Op)) l Ω = 0) := by
  induction l with
  | nil => exact Or.inl ⟨[], rfl, rfl, rfl⟩
  | cons a l ih =>
    have le : l.length ≤ k := Nat.le_of_succ_le_succ len
    rcases ih (le.trans (Nat.le_succ _)) with ⟨r,eq,w,z⟩ | ⟨b,z⟩
    · cases a with
      | inl i =>
        left
        refine ⟨i::r, by simp [eq], ?_, ?_⟩
        · rw [run,w]; rfl
        · rw [run,z]; rfl
      | inr j =>
        right
        rw [run,w]
        exact ⟨h j r (eq ▸ le),rfl⟩
    · right
      constructor
      · rw [run]
        exact ((inputs D P a).le_of_opNorm_le (mixed d p a) _).trans (by simpa)
      · rw [run,z,map_zero]

theorem small_comparison (u v s t : H) (ε : ℝ) (hu : ‖u‖ ≤ 1) (hv : ‖v‖ ≤ 1)
    (a : u = s ∨ (‖u‖ ≤ ε ∧ s = 0)) (b : v = t ∨ (‖v‖ ≤ ε ∧ t = 0)) (e : 0 ≤ ε) :
    ‖⟪u,v⟫_ℂ - ⟪s,t⟫_ℂ‖ ≤ ε := by
  rcases a with rfl | ⟨b₁,rfl⟩
  · rcases b with rfl | ⟨b₂,rfl⟩
    · simpa
    · rw [inner_zero_right, sub_zero]
      exact (norm_inner_le_norm _ _).trans
        ((mul_le_mul_of_nonneg_right hu (norm_nonneg _)).trans (by simpa))
  · rw [inner_zero_left, sub_zero]
    exact (norm_inner_le_norm _ _).trans
      ((mul_le_mul_of_nonneg_left hv (norm_nonneg _)).trans (by simpa))

theorem thin_moments (D : I → Op) (P : J → Op) (Ω : H) (k : ℕ) (ε : ℝ)
    (hd : sa D) (hp : sa P) (hΩ : ‖Ω‖ = 1) (e : 0 ≤ ε)
    (d : ∀ i, ‖D i‖ ≤ 1) (p : ∀ j, ‖P j‖ ≤ 1)
    (h : ∀ (j : J) (r : List I), r.length ≤ k → ‖P j (run D r Ω)‖ ≤ ε)
    (l : List (I ⊕ J)) (len : l.length ≤ 2*k+2) :
    ‖moment (inputs D P) Ω l - moment (inputs D (0 : J → Op)) Ω l‖ ≤ ε := by
  have cols (r : List (I ⊕ J)) (hr : r.length ≤ k+1) :
      run (inputs D P) r Ω = run (inputs D (0 : J → Op)) r Ω ∨
      (‖run (inputs D P) r Ω‖ ≤ ε ∧ run (inputs D (0 : J → Op)) r Ω = 0) := by
    rcases short_column D P Ω k ε d p h r hr with ⟨s,_,a,b⟩ | w
    · exact Or.inl (a.trans b.symm)
    · exact Or.inr w
  have z : sa (0 : J → Op) := by intro j v w; simp
  have a := cols (l.take (k+1)).reverse (by rw [List.length_reverse,List.length_take]; omega)
  have b := cols (l.drop (k+1)) (by rw [List.length_drop]; omega)
  have x := split (inputs_sa hd hp) Ω (l.take (k+1)).reverse (l.drop (k+1))
  have y := split (inputs_sa hd z) Ω (l.take (k+1)).reverse (l.drop (k+1))
  rw [List.reverse_reverse, List.take_append_drop] at x y
  rw [x,y]
  exact small_comparison _ _ _ _ ε ((contraction (mixed d p) Ω _).trans hΩ.le)
    ((contraction (mixed d p) Ω _).trans hΩ.le) a b e

theorem projection_test (ψ v : H) (e : ‖ψ‖ = 1) :
    ‖InnerProductSpace.rankOne ℂ ψ ψ v‖ = ‖⟪ψ,v⟫_ℂ‖ := by
  simp [InnerProductSpace.rankOne_apply,norm_smul,e]

theorem double_bracket (R X : Op) (h : R * R = 1) :
    bracket R (bracket R X) = (2:ℂ) • (X-R*X*R) := by
  have u : bracket R (bracket R X) = (R*R)*X+X*(R*R)-(R*X*R+R*X*R) := by
    unfold bracket
    noncomm_ring
  rw [u,h,one_mul,mul_one]
  module

theorem finite_pulse (R X : Op) (h : R * R = 1) (a b : ℂ) (unit : a*a+b*b = 1) :
    (a • (1:Op) + (Complex.I*b) • R) * X *
       (a • (1:Op) - (Complex.I*b) • R) =
    X + (a*b*Complex.I) • bracket R X - (b*b/2) • bracket R (bracket R X) := by
  rw [double_bracket R X h]
  have k : (Complex.I*b)*(Complex.I*b) = -(b*b) := by
    rw [mul_mul_mul_comm,Complex.I_mul_I,neg_one_mul]
  have v : a*a = 1-b*b := eq_sub_of_add_eq unit
  simp only [bracket,add_mul,mul_sub,smul_mul_assoc,mul_smul_comm,one_mul,mul_one,smul_add,smul_smul,k,v]
  module

end
end LetterVI.Spectral
