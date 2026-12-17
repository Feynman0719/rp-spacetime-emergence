import Mathlib.Basic.Complex.Basic

/-! Slice separation on arbitrary index sets. The analytical hypothesis
that slices of a spatial product belong to each factor is external to this lemma. -/
namespace LocalVI.Slices
variable {I J W : Type*} [DecidableEq J]

def scalar (z : ℂ) (j l : J) := if j = l then z else 0
def visible (a : I → I → ℂ) (i k : I) (j l : J) := scalar (a i k) j l

/-- All matrix entries of both sets of slices are specified in the same bases. -/
def sliced (A : W → Set (I → I → ℂ)) (D : W → Set (J → J → ℂ))
    (x : I → I → J → J → ℂ) : Prop :=
  (∀ w j l, (fun i k => x i k j l) ∈ A w) ∧
  (∀ w i k, x i k ∈ D w)

theorem tensor_collapse (j₀ : J)
    (A : W → Set (I → I → ℂ)) (D : W → Set (J → J → ℂ))
    (hzero : ∀ w, (fun _ _ => 0) ∈ A w)
    (hsc : ∀ z, (∀ w, z ∈ D w) ↔ ∃ c, z = scalar c)
    (x : I → I → J → J → ℂ) :
    sliced A D x ↔ ∃ a, (∀ w, a ∈ A w) ∧ x = visible a := by
  constructor
  · rintro ⟨hA, hD⟩
    refine ⟨fun i k => x i k j₀ j₀, fun w => hA w j₀ j₀, ?_⟩
    funext i k
    obtain ⟨c, hc⟩ := (hsc (x i k)).mp (fun w => hD w i k)
    change x i k = scalar (x i k j₀ j₀)
    rw [hc, show scalar c j₀ j₀ = c by simp [scalar]]
  · rintro ⟨a, ha, rfl⟩
    constructor
    · intro w j l
      by_cases he : j = l
      · simpa [visible, scalar, he] using ha w
      · simpa [visible, scalar, he] using hzero w
    · intro w i k
      exact (hsc _).mpr ⟨a i k, rfl⟩ w

/-- The vacuum column has only the hidden vacuum index. -/
theorem vacuum_column (a : I → I → ℂ) (i₀ : I) {j j₀ : J} (hj : j ≠ j₀) (i : I) :
    visible a i i₀ j j₀ = 0 := ite_eq_right hj

end LocalVI.Slices
