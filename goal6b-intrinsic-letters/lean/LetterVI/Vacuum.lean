import LetterVI.Corners
import Mathlib.Analysis.InnerProductSpace.Adjoint

namespace LetterVI.Vacuum

/-! The corner obstruction for bounded operators on a complex Hilbert space. -/
open LetterVI.Corners
open scoped InnerProductSpace ComplexConjugate
noncomputable section

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
local notation "Op" => H →L[ℂ] H

theorem phase_adjoint (p : Op) (h : star p = p) (z : ℂ) :
    star (phase p z) = phase p (conj z) := by
  simp only [phase, star_add, star_sub, star_one, h, star_smul, Complex.star_def]

theorem phase_unitary (p : Op) (hs : star p = p) (he : p*p = p)
    (z : ℂ) (hz : z * conj z = 1) :
    star (phase p z) * phase p z = 1 ∧ phase p z * star (phase p z) = 1 := by
  rw [phase_adjoint p hs]
  exact ⟨phase_inverse he ((mul_comm _ _).trans hz), phase_inverse he hz⟩

omit [CompleteSpace H] in
theorem phase_commutes (p x : Op) (z : ℂ) (h : p*x = x*p) :
    phase p z * x = x * phase p z := by
  simp only [phase, add_mul, mul_add, sub_mul, mul_sub, one_mul, mul_one,
    smul_mul_assoc, mul_smul_comm, h]

theorem adjoint_kills (Ω : H) (p x : Op) (hs : star p = p) (hp : p Ω = Ω) :
    (star ((1-p)*x*p)) Ω = 0 := by
  simp only [star_mul, star_sub, star_one, hs, mul_apply_eq_comp,
    sub_apply, one_apply_eq_self, hp, sub_self, map_zero]

theorem separating_collapse (Ω : H) (p : Op)
    (hs : star p = p) (hp : p Ω = Ω)
    (range_p : ∀ v, p v = ⟪Ω, v⟫_ℂ • Ω)
    (M : Submodule ℂ (Op)) (one : (1 : Op) ∈ M)
    (adj : ∀ x, x ∈ M → star x ∈ M)
    (sep : ∀ x, x ∈ M → x Ω = 0 → x = 0)
    {z w : ℂ} (h : 1+z+w = 0) (hz : z*z = w) (hw : w*w = z) (hi : z*w = 1)
    (first : ∀ x, x ∈ M → phase p z * x * phase p w ∈ M)
    (second : ∀ x, x ∈ M → phase p w * x * phase p z ∈ M)
    (x : Op) (hx : x ∈ M) : x = ⟪Ω, x Ω⟫_ℂ • (1 : Op) := by
  have he := belongs M h hz hw hi hx (first x hx) (second x hx)
  have hz' : star ((1-p)*x*p) = 0 := sep _ (adj _ he) (adjoint_kills Ω p x hs hp)
  have qx : (1-p)*x*p = 0 := by simpa using congrArg star hz'
  have v := DFunLike.congr_fun qx Ω
  simp only [mul_apply_eq_comp, sub_apply,
    one_apply_eq_self, zero_apply, hp] at v
  apply sub_eq_zero.mp
  apply sep _ (M.sub_mem hx (M.smul_mem _ one))
  simpa only [sub_apply, smul_apply,
    one_apply_eq_self, range_p] using v

end

end LetterVI.Vacuum
