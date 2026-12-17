import LetterVI.Gram

namespace LetterVI.Depth

/-! Optimal order of a word law. The alphabet index can itself include time labels. -/
open scoped InnerProductSpace
open Submodule LetterVI.Gram
noncomputable section

variable {ι H F : Type*}
variable [NormedAddCommGroup H] [InnerProductSpace ℂ H]
variable [NormedAddCommGroup F] [InnerProductSpace ℂ F]

def run (X : ι → H →L[ℂ] H) : List ι → H → H
  | [], x => x
  | i::l, x => X i (run X l x)

def sa (X : ι → H →L[ℂ] H) : Prop :=
  ∀ i v w, ⟪v,X i w⟫_ℂ = ⟪X i v,w⟫_ℂ

def moment (X : ι → H →L[ℂ] H) (Ω : H) (l : List ι) : ℂ := ⟪Ω,run X l Ω⟫_ℂ

theorem append (X : ι → H →L[ℂ] H) (x : H) (a b : List ι) :
    run X (a ++ b) x = run X a (run X b x) := by
  induction a with
  | nil => rfl
  | cons i a ih => simp only [List.cons_append, run, ih]

theorem reverse {X : ι → H →L[ℂ] H} (h : sa X) (v w : H) (l : List ι) :
    ⟪v,run X l w⟫_ℂ = ⟪run X l.reverse v,w⟫_ℂ := by
  induction l generalizing v with
  | nil => rfl
  | cons i l ih =>
    rw [run, h, ih, List.reverse_cons, append, run, run]

theorem split {X : ι → H →L[ℂ] H} (h : sa X) (Ω : H) (l r : List ι) :
    moment X Ω (l.reverse ++ r) = ⟪run X l Ω,run X r Ω⟫_ℂ := by
  rw [moment, append, reverse h, List.reverse_reverse]

theorem even_blind {X Y : ι → H →L[ℂ] H} (hx : sa X) (hy : sa Y)
    (Ω : H) (k : ℕ) (same : ∀ l : List ι, l.length ≤ k → run X l Ω = run Y l Ω)
    (l : List ι) (h : l.length ≤ 2*k) : moment X Ω l = moment Y Ω l := by
  have e := same (l.take k).reverse (by rw [List.length_reverse,List.length_take]; omega)
  have f := same (l.drop k) (by rw [List.length_drop]; omega)
  have x := split hx Ω (l.take k).reverse (l.drop k)
  have y := split hy Ω (l.take k).reverse (l.drop k)
  rw [List.reverse_reverse, List.take_append_drop, e, f] at x
  rw [List.reverse_reverse, List.take_append_drop] at y
  exact x.trans y.symm

def columns (X : ι → H →L[ℂ] H) (Ω : H) (k : ℕ) (l : {l : List ι // l.length ≤ k}) : H :=
  run X l.val Ω

theorem odd_recovers [CompleteSpace H] [CompleteSpace F]
    {X : ι → H →L[ℂ] H} {Y : ι → F →L[ℂ] F} (hx : sa X) (hy : sa Y)
    (Ω : H) (Ψ : F) (k : ℕ)
    (dx : Dense (↑(span ℂ (Set.range (columns X Ω k))) : Set H))
    (dy : Dense (↑(span ℂ (Set.range (columns Y Ψ k))) : Set F))
    (h : ∀ l : List ι, l.length ≤ 2*k+1 → moment X Ω l = moment Y Ψ l) :
    ∃ U : H ≃ₗᵢ[ℂ] F, U Ω = Ψ ∧
      (∀ l, U (columns X Ω k l) = columns Y Ψ k l) ∧ ∀ i v, U (X i v) = Y i (U v) := by
  have g : ∀ i j, ⟪columns X Ω k i, columns X Ω k j⟫_ℂ =
      ⟪columns Y Ψ k i, columns Y Ψ k j⟫_ℂ := by
    rintro ⟨a,ha⟩ ⟨b,hb⟩
    have e := h (a.reverse ++ b) (by rw [List.length_append,List.length_reverse]; omega)
    rw [split hx, split hy] at e
    exact e
  obtain ⟨U,u⟩ := unitary_of_gram _ _ dx dy g
  refine ⟨U,u ⟨[],Nat.zero_le k⟩,u,?_⟩
  intro i
  apply intertwine _ _ U dx u
  rintro ⟨a,ha⟩ ⟨b,hb⟩
  have e := h (a.reverse ++ i::b) (by
    rw [List.length_append,List.length_reverse,List.length_cons]; omega)
  rw [split hx, split hy, run, run] at e
  exact e

theorem transport_words {X : ι → H →L[ℂ] H} {Y : ι → F →L[ℂ] F}
    (U : H ≃ₗᵢ[ℂ] F) (Ω : H) (Ψ : F) (hp : U Ω = Ψ)
    (u : ∀ i v, U (X i v) = Y i (U v)) (l : List ι) :
    U (run X l Ω) = run Y l Ψ := by
  induction l with
  | nil => exact hp
  | cons i l ih => rw [run,run,u,ih]

theorem transport_moments {X : ι → H →L[ℂ] H} {Y : ι → F →L[ℂ] F}
    (U : H ≃ₗᵢ[ℂ] F) (Ω : H) (Ψ : F) (hp : U Ω = Ψ)
    (u : ∀ i v, U (X i v) = Y i (U v)) (l : List ι) :
    moment X Ω l = moment Y Ψ l := by
  rw [moment,moment, ← U.inner_map_map, hp, transport_words U Ω Ψ hp u]

theorem shift_agreement {X : ι → H →L[ℂ] H} {Y : ι → F →L[ℂ] F}
    {Ω : H} {Ψ : F} (k : ℕ) (U : H ≃ₗᵢ[ℂ] F)
    (dx : Dense (↑(span ℂ (Set.range (columns X Ω k))) : Set H))
    (V : H →L[ℂ] H) (W : F →L[ℂ] F)
    (s : {l : List ι // l.length ≤ k} → {l : List ι // l.length ≤ k})
    (u : ∀ l, U (columns X Ω k l) = columns Y Ψ k l)
    (v : ∀ l, V (columns X Ω k l) = columns X Ω k (s l))
    (w : ∀ l, W (columns Y Ψ k l) = columns Y Ψ k (s l)) :
    ∀ a, U (V a) = W (U a) := by
  let U₀ := U.toContinuousLinearEquiv.toContinuousLinearMap
  have e : U₀.comp V = W.comp U₀ := by
    apply ContinuousLinearMap.ext_on dx
    rintro _ ⟨l,rfl⟩
    change U (V (columns X Ω k l)) = W (U (columns X Ω k l))
    rw [v, u, u, w]
  exact fun a => DFunLike.congr_fun e a

end

end LetterVI.Depth
