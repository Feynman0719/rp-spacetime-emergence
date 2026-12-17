import Mathlib.Algebra.Group.Action.Basic
import Mathlib.Tactic.Choose
import Mathlib.Data.Set.Image

namespace LetterVI.Stabilizer

/-! Ambiguity of an output on a transitive input class. -/

variable {G I O : Type*} [Group G] [MulAction G I] [MulAction G O]

theorem stabilizer_necessary (select : I → O)
    (natural : ∀ (g : G) i, select (g • i) = g • select i)
    {i : I} {g : G} (fixed : g • i = i) : g • select i = select i := by
  rw [← natural, fixed]

theorem same_transport {i : I} {o : O}
    (st : ∀ g : G, g • i = i → g • o = o)
    {g k : G} (h : g • i = k • i) : g • o = k • o := by
  have ht : (k⁻¹ * g) • i = i := by rw [mul_smul, h, inv_smul_smul]
  have ho := st _ ht
  rw [mul_smul] at ho
  calc
    g • o = k • (k⁻¹ • (g • o)) := (smul_inv_smul k _).symm
    _ = _ := congrArg (fun z : O => k • z) ho

theorem transitive_sufficiency {i : I} {o : O}
    (st : ∀ g : G, g • i = i → g • o = o)
    (trans : ∀ j : I, ∃ g : G, g • i = j) :
    ∃ select : I → O, select i = o ∧ ∀ (g : G) j, select (g • j) = g • select j := by
  choose f hf using trans
  refine ⟨fun j => f j • o, st _ (hf i), ?_⟩
  intro g j
  change f (g • j) • o = g • f j • o
  rw [← mul_smul]
  apply same_transport st
  rw [hf, mul_smul, hf]

theorem no_selection (i : I) (g : G) (h : g • i = i)
    (none : ∀ o : O, g • o ≠ o) :
    ¬∃ select : I → O, ∀ (k : G) j, select (k • j) = k • select j := by
  rintro ⟨select, hn⟩
  exact none _ (stabilizer_necessary select hn h)

theorem orbit_obstruction {A B C : Type*} (input : A → B) (target : A → C)
    {x y : A} (eq : input x = input y) (ne : target x ≠ target y) :
    ¬∃ decoder : B → C, ∀ a, decoder (input a) = target a := by
  rintro ⟨decoder, h⟩
  exact ne ((h x).symm.trans ((congrArg decoder eq).trans (h y)))

/-- The decoder only needs to be defined on realizable records. -/
theorem partition_sufficiency {A B C : Type*} (input : A → B) (target : A → C)
    (hc : ∀ x y, input x = input y → target x = target y) :
    ∃ decoder : Set.range input → C, ∀ a, decoder ⟨input a, a, rfl⟩ = target a := by
  classical
  refine ⟨fun b => target (Classical.choose b.property), ?_⟩
  intro a
  apply hc
  exact Classical.choose_spec (show input a ∈ Set.range input from ⟨a, rfl⟩)

end LetterVI.Stabilizer
