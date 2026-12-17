import LocalVI.Heat
import Mathlib.LinearAlgebra.Dual.Lemmas
import Mathlib.LinearAlgebra.FreeModule.Finite.Matrix
import Mathlib.Analysis.InnerProductSpace.Basic

/-! Finite-dimensional extraction of isotropic local modes, even after
moment cancellation. This part does not use field equations. -/
noncomputable section
namespace LocalVI.Modes
open Module Finset
variable {V : Type*} [AddCommGroup V] [Module ℝ V] [FiniteDimensional ℝ V]

/-- No nondegeneracy is needed. Each step costs at most two real dimensions. -/
theorem skew_isotropic (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ)
    (skew : ∀ x y, B x y = - B y x) (q : ℕ) (hq : 2*q ≤ finrank ℝ V) :
    ∃ S : Submodule ℝ V, q ≤ finrank ℝ S ∧ ∀ x ∈ S, ∀ y ∈ S, B x y = 0 := by
  induction q with
  | zero =>
    refine ⟨⊥, Nat.zero_le _, ?_⟩
    intro x hx y _
    have hx0 : x = 0 := by simpa using hx
    simp [hx0]
  | succ q ih =>
    obtain ⟨S,hS,iso⟩ := ih (by omega)
    by_cases done : q+1 ≤ finrank ℝ S
    · exact ⟨S,done,iso⟩
    let T : V →ₗ[ℝ] Dual ℝ S := S.subtype.dualMap.comp B
    have dual : finrank ℝ (Dual ℝ S) = finrank ℝ S := by
      change finrank ℝ (S →ₗ[ℝ] ℝ) = _
      rw [finrank_linearMap, finrank_self, mul_one]
    have hr := (LinearMap.range T).finrank_le
    rw [dual] at hr
    have hker : ¬ LinearMap.ker T ≤ S := by
      intro hk
      have hf := Submodule.finrank_mono hk
      have hn := T.finrank_range_add_finrank_ker
      omega
    obtain ⟨x,hx,out⟩ : ∃ x, x ∈ LinearMap.ker T ∧ x ∉ S := by
      by_contra! h
      exact hker (fun y hy => h y hy)
    have hz (v : V) (hv : v ∈ S) : B x v = 0 :=
      congrArg (fun f : Dual ℝ S => f ⟨v,hv⟩) (LinearMap.mem_ker.mp hx)
    let W := S ⊔ Submodule.span ℝ ({x} : Set V)
    have hlt : S < W := by
      refine lt_of_le_not_ge le_sup_left ?_
      intro hw
      exact out (hw ((show Submodule.span ℝ ({x} : Set V) ≤ W from le_sup_right)
        (Submodule.subset_span (Set.mem_singleton x))))
    have dim := Submodule.finrank_lt_finrank_of_lt hlt
    refine ⟨W, by omega, ?_⟩
    intro y hy z hzz
    obtain ⟨a,ha,c,hc,rfl⟩ := Submodule.mem_sup.mp hy
    obtain ⟨b,hb,d,hd,rfl⟩ := Submodule.mem_sup.mp hzz
    obtain ⟨s,rfl⟩ := Submodule.mem_span_singleton.mp hc
    obtain ⟨t,rfl⟩ := Submodule.mem_span_singleton.mp hd
    have hax : B a x = 0 := by rw [skew, hz a ha, neg_zero]
    have hxx : B x x = 0 := by linarith [skew x x]
    simp [map_add, map_smul, iso a ha b hb, hax, hxx, hz b hb]

theorem moment_kernel {q j : ℕ} (hj : j ≤ 2*q)
    (M : (Fin (4*q) → ℝ) →ₗ[ℝ] (Fin j → ℝ)) :
    2*q ≤ finrank ℝ (LinearMap.ker M) := by
  have hr := (LinearMap.range M).finrank_le
  have hn := M.finrank_range_add_finrank_ker
  rw [finrank_pi, Fintype.card_fin] at hr hn
  omega

theorem after_moments {q j : ℕ} (hj : j ≤ 2*q)
    (M : (Fin (4*q) → ℝ) →ₗ[ℝ] (Fin j → ℝ))
    (B : (LinearMap.ker M) →ₗ[ℝ] (LinearMap.ker M) →ₗ[ℝ] ℝ)
    (skew : ∀ x y, B x y = - B y x) :
    ∃ S : Submodule ℝ (LinearMap.ker M), q ≤ finrank ℝ S ∧
      ∀ x ∈ S, ∀ y ∈ S, B x y = 0 :=
  skew_isotropic B skew q (moment_kernel hj M)

theorem angular_count (q : ℕ) :
    (q:ℝ) * (∑ j ∈ range q, (2*((j:ℝ)+q)+1)) = 3*q^3 := by
  have h := LocalVI.Heat.helicity (2*q) q (by omega)
  rw [show 2*q-q=q by omega] at h
  rw [h]
  push_cast
  ring

/-- Bound the complex span using the real form estimates for both parts. -/
theorem compression {H : Type*} [NormedAddCommGroup H] [NormedSpace ℂ H]
    {x y : H} {a b c : ℝ} (hx : ‖x‖^2 ≤ c*a) (hy : ‖y‖^2 ≤ c*b) :
    ‖x + Complex.I • y‖^2 ≤ 2*c*(a+b) := by
  have h := norm_add_le x (Complex.I • y)
  rw [norm_smul, Complex.norm_I, one_mul] at h
  have hh := pow_le_pow_left₀ (norm_nonneg _) h 2
  nlinarith only [sq_nonneg (‖x‖-‖y‖), hx, hy, hh]

end LocalVI.Modes
