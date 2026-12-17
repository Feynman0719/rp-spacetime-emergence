import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Recovering pure displacements by a word in the modular group. -/
namespace LocalVI.Displacements
variable {V : Type*} [AddCommGroup V] [Module ℝ V]

theorem fixed_difference {G : Type*} [Group G] (T : V → G) (hinj : Function.Injective T)
    (add : ∀ x y, T (x+y) = T x * T y)
    (g : G) (L : V →ₗ[ℝ] V) (cov : ∀ x, g * T x = T (L x) * g)
    (ab : ∀ h : G, g * (h * g * h⁻¹) = (h * g * h⁻¹) * g) (x : V) :
    L (x - L x) = x - L x := by
  have hzero : T 0 = 1 := by
    apply mul_left_cancel (a := T 0)
    rw [← add, add_zero, mul_one]
  have hinv : (T x)⁻¹ = T (-x) := by
    apply mul_left_cancel (a := T x)
    rw [← add, add_neg_cancel, hzero, mul_inv_cancel]
  have h : T x * g * (T x)⁻¹ = T (x - L x) * g := by
    rw [hinv, mul_assoc, cov, ← mul_assoc, ← add, map_neg, sub_eq_add_neg]
  have hcomm := ab (T x)
  rw [h, ← mul_assoc, cov] at hcomm
  exact hinj (mul_right_cancel (mul_right_cancel hcomm))

/-- A symmetric form of Lorentz signature has a vector e whose orthogonal
complement contains no nonzero null vector. This assumption is used twice. -/
theorem lorentz_rigidity (B : V → V → ℝ)
    (sym : ∀ x y, B x y = B y x)
    (sub : ∀ x y z, B x (y-z) = B x y - B x z)
    (e : V) (definite : ∀ x, B e x = 0 → B x x = 0 → x = 0)
    (L : V →ₗ[ℝ] V) (iso : ∀ x y, B (L x) (L y) = B x y)
    (fixed : ∀ x, L (x - L x) = x - L x) : ∀ x, L x = x := by
  have cross (x y : V) : B (L x) (y - L y) = B x (y - L y) := by
    simpa only [fixed] using iso x (y - L y)
  have nul (x : V) : B (x - L x) (x - L x) = 0 := by
    rw [sub, sym _ x, sym _ (L x), cross, sub_self]
  have hxe (x : V) : B x (x - L x) = 0 := by
    have t := cross x x
    rw [sub, iso, sym (L x) x, sub] at t
    rw [sub]
    linarith
  have he : L e = e := (sub_eq_zero.mp (definite _ (hxe e) (nul e))).symm
  intro x
  have hex : B e (x - L x) = 0 := by
    have t := iso e x
    rw [he] at t
    rw [sub, t, sub_self]
  exact (sub_eq_zero.mp (definite _ hex (nul x))).symm

section Coordinates
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
def eta (x y : ℝ × E) : ℝ := x.1 * y.1 - inner ℝ x.2 y.2

theorem minkowski (L : (ℝ × E) →ₗ[ℝ] (ℝ × E))
    (iso : ∀ x y, eta (L x) (L y) = eta x y)
    (fixed : ∀ x, L (x - L x) = x - L x) : ∀ x, L x = x := by
  apply lorentz_rigidity eta _ _ (1, (0 : E)) _ L iso fixed
  · intro x y
    unfold eta
    rw [mul_comm, real_inner_comm]
  · intro x y z
    simp only [eta, Prod.fst_sub, Prod.snd_sub, inner_sub_right]
    ring
  · rintro ⟨a,b⟩ he hn
    simp [eta] at he
    simp [eta, he] at hn
    simp [he, hn]

theorem modular_word_filter {G : Type*} [Group G]
    (T : ℝ × E → G) (hinj : Function.Injective T)
    (add : ∀ x y, T (x+y) = T x * T y)
    (g : G) (L : (ℝ × E) →ₗ[ℝ] (ℝ × E))
    (cov : ∀ x, g * T x = T (L x) * g)
    (ab : ∀ h : G, g * (h * g * h⁻¹) = (h * g * h⁻¹) * g)
    (iso : ∀ x y, eta (L x) (L y) = eta x y) :
    ∀ x, L x = x :=
  minkowski L iso (fixed_difference T hinj add g L cov ab)

end Coordinates
end LocalVI.Displacements
