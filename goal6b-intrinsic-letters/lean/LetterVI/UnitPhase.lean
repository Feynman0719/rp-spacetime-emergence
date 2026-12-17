import LetterVI.Vacuum
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum

namespace LetterVI.UnitPhase

/-! The order-three obstruction on an actual complex Hilbert space. -/
open LetterVI.Corners LetterVI.Vacuum
open scoped InnerProductSpace ComplexConjugate
noncomputable section

theorem third_root :
    ∃ z : ℂ, 1 + z + conj z = 0 ∧ z*z = conj z ∧ conj z * conj z = z ∧
    z * conj z = 1 := by
  let a : ℂ := ↑(Real.sqrt 3) * Complex.I
  have h : a*a = -3 := by
    have h3 : (↑(Real.sqrt 3) : ℂ)^2 = 3 := by
      exact_mod_cast Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
    unfold a
    rw [mul_mul_mul_comm, ← pow_two, h3, Complex.I_mul_I]
    ring
  have ha : conj a = -a := by simp [a]
  refine ⟨(a-1)/2, ?_⟩
  rw [map_div₀, map_sub, ha, map_one, map_ofNat]
  refine ⟨by ring, ?_, ?_, ?_⟩
  · linear_combination h/4
  · linear_combination h/4
  · linear_combination -h/4

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
local notation "Op" => H →L[ℂ] H

theorem no_invariant_choice (Ω : H) (p : Op)
    (hs : star p = p) (hp : p Ω = Ω) (r : ∀ v, p v = ⟪Ω, v⟫_ℂ • Ω)
    (M : StarSubalgebra ℂ (Op)) (sep : ∀ x ∈ M, x Ω = 0 → x = 0)
    (inv : ∀ z : ℂ, z ^ 3 = 1 → ∀ x ∈ M, phase p z * x * star (phase p z) ∈ M)
    (x : Op) (hx : x ∈ M) : x = ⟪Ω,x Ω⟫_ℂ • (1 : Op) := by
  obtain ⟨z,h,hz,hw,hi⟩ := third_root
  have hz3 : z ^ 3 = 1 := by
    calc z ^ 3 = z * (z * z) := by ring
      _ = z * conj z := by rw [hz]
      _ = 1 := hi
  have hzc3 : (conj z) ^ 3 = 1 := by
    calc (conj z) ^ 3 = (conj z * conj z) * conj z := by ring
      _ = z * conj z := by rw [hw]
      _ = 1 := hi
  refine separating_collapse Ω p hs hp r M.toSubalgebra.toSubmodule (one_mem M)
    (fun b h' => show star b ∈ M from star_mem (show b ∈ M from h')) sep h hz hw hi ?_ ?_ x hx
  · intro b hb
    have e := inv z hz3 b hb
    rw [phase_adjoint p hs] at e
    exact e
  · intro b hb
    have e := inv (conj z) hzc3 b hb
    rw [phase_adjoint p hs, starRingEnd_self_apply] at e
    exact e
end

end LetterVI.UnitPhase
