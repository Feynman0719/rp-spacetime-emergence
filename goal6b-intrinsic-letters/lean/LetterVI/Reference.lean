import LetterVI.Depth
import LetterVI.Response
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

namespace LetterVI.Reference

/-! A known reference and independently inserted unknown letters. -/
open LetterVI.Depth LetterVI.Response
open scoped InnerProductSpace ComplexConjugate
noncomputable section

variable {H I J : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
local notation "Op" => H →L[ℂ] H

def inputs (D : I → Op) (X : J → Op) : I ⊕ J → Op := Sum.elim D X

theorem inputs_sa {D : I → Op} {X : J → Op} (hd : sa D) (hx : sa X) :
    sa (inputs D X) := by
  rintro (i|j)
  · exact hd i
  · exact hx j

theorem zero_prefix (D : I → Op) (Ω : H) (l : List (I ⊕ J)) :
    run (inputs D 0) l Ω = 0 ∨
    ∃ r : List I, r.length = l.length ∧ run (inputs D 0) l Ω = run D r Ω := by
  induction l with
  | nil => exact Or.inr ⟨[], rfl, rfl⟩
  | cons i t ih =>
    cases i with
    | inr j => exact Or.inl rfl
    | inl i =>
      change D i (run (inputs D 0) t Ω) = 0 ∨ _
      rcases ih with h | ⟨r,h,e⟩
      · exact Or.inl (by rw [h,map_zero])
      · exact Or.inr ⟨i::r, by simp [h], congrArg (D i) e⟩

theorem blind_prefix (D : I → Op) (X : J → Op) (Ω : H) (k : ℕ)
    (h : ∀ (j : J) (r : List I), r.length < k → X j (run D r Ω) = 0)
    (l : List (I ⊕ J)) (len : l.length ≤ k) :
    run (inputs D X) l Ω = run (inputs D 0) l Ω := by
  induction l with
  | nil => rfl
  | cons i t ih =>
    have ht : t.length < k := len
    rw [run, run, ih ht.le]
    cases i with
    | inl i => rfl
    | inr j =>
      change X j (run (inputs D 0) t Ω) = 0
      rcases zero_prefix D Ω t with a | ⟨r,hr,e⟩
      · rw [a,map_zero]
      · rw [e]
        exact h j r (hr ▸ ht)

theorem blind_moments {D : I → Op} {X : J → Op} (hd : sa D) (hx : sa X) (Ω : H)
    (k : ℕ) (h : ∀ (j : J) (r : List I), r.length < k → X j (run D r Ω) = 0)
    (l : List (I ⊕ J)) (len : l.length ≤ 2*k) :
    moment (inputs D X) Ω l = moment (inputs D 0) Ω l := by
  have z : sa (0 : J → Op) := by intro i v w; simp
  exact even_blind (inputs_sa hd hx) (inputs_sa hd z) Ω k (blind_prefix D X Ω k h) l len

def probe (Ω u : H) : Op :=
  InnerProductSpace.rankOne ℂ u Ω + InnerProductSpace.rankOne ℂ Ω u

theorem probe_apply (Ω u v : H) :
    probe Ω u v = ⟪Ω,v⟫_ℂ • u + ⟪u,v⟫_ℂ • Ω := by
  simp [probe, InnerProductSpace.rankOne_apply]

theorem probe_sa (Ω u x y : H) :
    ⟪x,probe Ω u y⟫_ℂ = ⟪probe Ω u x,y⟫_ℂ := by
  simp only [probe_apply, inner_add_left, inner_add_right, inner_smul_left,
    inner_smul_right, inner_conj_symm]
  ring

theorem probe_column (Ω u : H) (e : ‖Ω‖ = 1) (orth : ⟪u,Ω⟫_ℂ = 0) :
    probe Ω u Ω = u := by
  simp [probe_apply, inner_self_eq_norm_sq_to_K, e, orth]

theorem r_signal (Ω u : H) (e : ‖Ω‖ = 1) (hu : ⟪u,Ω⟫_ℂ = 0) (X : Op)
    (hx : ∀ x y, ⟪x,X y⟫_ℂ = ⟪X x,y⟫_ℂ) :
    (Complex.I * ⟪Ω,bracket (probe Ω u) X Ω⟫_ℂ).re = -2 * (⟪u,X Ω⟫_ℂ).im := by
  rw [linear_formula Ω _ _ (probe_sa Ω u Ω) (hx Ω), probe_column Ω u e hu]

theorem s_signal (Ω u v : H) (e : ‖Ω‖ = 1)
    (hu : ⟪u,Ω⟫_ℂ = 0) (hv : ⟪v,Ω⟫_ℂ = 0) (X : Op)
    (hx : ∀ x y, ⟪x,X y⟫_ℂ = ⟪X x,y⟫_ℂ) :
    -(⟪Ω,bracket (probe Ω u) (bracket X (probe Ω v)) Ω⟫_ℂ).re =
      -2 * (⟪u,X v - ⟪Ω,X Ω⟫_ℂ • v⟫_ℂ).re := by
  have skew : ∀ w, ⟪Ω,bracket X (probe Ω v) w⟫_ℂ = -⟪bracket X (probe Ω v) Ω,w⟫_ℂ := by
    intro w
    simp only [bracket, sub_apply, mul_apply_eq_comp, inner_sub_right, inner_sub_left]
    rw [hx, probe_sa, probe_sa, hx, neg_sub]
  rw [second_formula Ω _ _ (probe_sa Ω u Ω) skew, probe_column Ω u e hu, bracket,
    sub_apply, mul_apply_eq_comp, mul_apply_eq_comp, probe_column Ω v e hv,
    probe_apply, inner_sub_right, inner_add_right, inner_smul_right, inner_smul_right,
    hu, mul_zero, add_zero, inner_sub_right, inner_smul_right]

theorem early_phase (u v : H) :
    (⟪Complex.I • u,v⟫_ℂ).re = (⟪u,v⟫_ℂ).im ∧
    (⟪Complex.I • u,v⟫_ℂ).im = -(⟪u,v⟫_ℂ).re := by
  simp [inner_smul_left, Complex.mul_re, Complex.mul_im]

theorem norm_budget {r s c d L : ℝ} (pos : 0 < L) (unit : c^2+d^2 = 1)
    (root : L^2 = s*L + r^2) : 2*r*c*d + s*d^2 ≤ L := by
  have e : L * (L - (2*r*c*d + s*d^2)) = (L*c-r*d)^2 := by
    linear_combination -L^2 * unit + d^2 * root
  exact sub_nonneg.mp (nonneg_of_mul_nonneg_right (e.symm ▸ sq_nonneg _) pos)

theorem cutoff_budget (D : ℕ → Op) (v w : ℕ → H) (b : ℝ)
    (small : ∀ j, ‖D j‖ ≤ 1) (start : v 0 = w 0)
    (full : ∀ j, v (j+1) = D j (v j))
    (loss : ∀ j, ‖D j (w j) - w (j+1)‖ ≤ b) (n : ℕ) :
    ‖v n - w n‖ ≤ n*b := by
  induction n with
  | zero => simp [start]
  | succ j ih =>
    rw [full, Nat.cast_succ, add_mul, one_mul]
    have h : ‖D j (v j) - D j (w j)‖ ≤ j*b := by
      rw [← map_sub]
      exact ((D j).le_of_opNorm_le (small j) _).trans (by simpa)
    exact (norm_sub_le_norm_sub_add_norm_sub _ (D j (w j)) _).trans (add_le_add h (loss j))

theorem high_corner (x y : H) (A : Op) (h : ‖A‖ ≤ 1) (b : ℝ)
    (hx : ‖x‖ ≤ b) (hy : ‖y‖ ≤ b) : ‖⟪x,A y⟫_ℂ‖ ≤ b^2 := by
  have hv : ‖A y‖ ≤ b := (A.le_of_opNorm_le h y).trans (by simpa)
  rw [sq]
  exact (norm_inner_le_norm _ _).trans (mul_le_mul hx hv (norm_nonneg _) ((norm_nonneg _).trans hx))

end
end LetterVI.Reference
