import Mathlib.Analysis.CStarAlgebra.Basic
import Mathlib.Algebra.Star.StarAlgHom
import Mathlib.Basic.Complex.Basic

/-! Algebraic part of the two exterior wedges argument. -/
namespace LocalVI.Parity

/-- Sector recursion after subtracting the vacuum. For a component of order n+2
the preceding output component couples only to orders n and n+2. The test
family separates the upper input. -/
theorem sector_elimination {V : ℕ → Type*} [∀ n, Zero (V n)] {I : Type*}
    (v : ∀ n, V n) (h₀ : v 0 = 0) (h₁ : v 1 = 0)
    (ann : ∀ n, I → V (n+2) → V (n+1))
    (create : ∀ n, I → V n → V (n+1))
    (zero : ∀ n i, create n i 0 = 0)
    (sep : ∀ n u, (∀ i, ann n i u = 0) → u = 0)
    (eqn : ∀ n i, ann n i (v (n+2)) = create n i (v n)) :
    ∀ n, v n = 0 := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    match n with
    | 0 => exact h₀
    | 1 => exact h₁
    | k+2 =>
      apply sep k
      intro i
      rw [eqn, ih k (by omega), zero]

variable {A : Type*} [Ring A] [StarRing A] [IsProperStar A] [Algebra ℂ A]
variable (σ : A ≃⋆ₐ[ℂ] A)
def IsScalar (x : A) : Prop := ∃ c : ℂ, x = c • (1 : A)

theorem odd_line (even : ∀ x, σ x = x → IsScalar x)
    {a b : A} (ha : σ a = -a) (hb : σ b = -b) (hna : a ≠ 0) :
    ∃ z : ℂ, b = z • a := by
  obtain ⟨c,hc⟩ := even (a * star a) (by rw [map_mul, map_star, ha, star_neg, neg_mul_neg])
  obtain ⟨d,hd⟩ := even (star a * b) (by rw [map_mul, map_star, ha, hb, star_neg, neg_mul_neg])
  have hn : c ≠ 0 := by
    intro h
    rw [h, zero_smul] at hc
    exact hna (mul_star_self_eq_zero.mp hc)
  have he : c • b = d • a := by
    calc
      c • b = (c • (1 : A)) * b := by rw [smul_mul_assoc, one_mul]
      _ = a * (star a * b) := by rw [← hc, mul_assoc]
      _ = d • a := by rw [hd, mul_smul_comm, mul_one]
  refine ⟨c⁻¹*d, ?_⟩
  rw [mul_smul, ← he, inv_smul_smul₀ hn]

/-- The symmetry can act on an algebraic directed union. Only odd lines
are excluded. No assumption of ergodicity on the full algebra is required. -/
theorem collapse {G : Type*} (T : G → A ≃⋆ₐ[ℂ] A)
    (inv : Function.Involutive σ)
    (even : ∀ x, σ x = x → IsScalar x)
    (cov : ∀ g a, σ (T g a) = T g (σ a))
    (noLine : ∀ a, σ a = -a → (∀ g, ∃ z : ℂ, T g a = z • a) → a = 0) :
    ∀ x : A, IsScalar x := by
  intro x
  apply even x
  have h : σ (x - σ x) = -(x - σ x) := by rw [map_sub, inv x, neg_sub]
  by_cases hz : x - σ x = 0
  · exact (sub_eq_zero.mp hz).symm
  · exfalso
    apply hz
    apply noLine _ h
    intro g
    apply odd_line σ even h _ hz
    rw [cov, h, map_neg]

end LocalVI.Parity
