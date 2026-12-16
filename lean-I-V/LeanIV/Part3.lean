module
public import Mathlib.Analysis.Matrix.PosDef
public import Mathlib.LinearAlgebra.Matrix.Rank
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

public section
set_option autoImplicit false

namespace LeanIV.Part3
open Matrix Filter Topology
open scoped ComplexOrder

variable {n k : Type*}

def boost (v : n → ℝ) : Matrix (Option n) (Option n) ℝ :=
  Matrix.of fun i j => match i,j with
    | none, some b => v b
    | some a, none => v a
    | _, _ => 0

variable [Fintype n]

theorem traceBoost (u v : n → ℝ) :
    (boost u * boost v).trace / 2 = u ⬝ᵥ v := by
  simp [Matrix.trace, Matrix.mul_apply, Fintype.sum_option, boost, dotProduct]

noncomputable def traceGram (V : Matrix n k ℝ) : Matrix k k ℝ :=
  Matrix.of fun i j => (boost (Vᵀ i) * boost (Vᵀ j)).trace / 2

theorem dimension [Fintype k] (V : Matrix n k ℝ) (h : Function.Surjective V.mulVec) :
    Fintype.card (Option n) = 1 + (traceGram V).rank := by
  have e : traceGram V = Vᵀ * V := by
    ext i j
    simp [traceGram, traceBoost, Matrix.mul_apply, dotProduct]
  rw [e, Matrix.rank_transpose_mul_self, Matrix.mulVec_surjective_iff_rank_eq_card.mp h,
    Fintype.card_option, Nat.add_comm]

theorem lorentzSigns {t : ℝ} (ht : t ≠ 0) {x : n → ℝ} (hx : x ≠ 0) :
    0 < t^2 - (0 : n → ℝ) ⬝ᵥ 0 ∧ (0:ℝ)^2 - x ⬝ᵥ x < 0 := by
  simp only [zero_dotProduct, sub_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow, zero_sub, neg_lt_zero]
  refine ⟨sq_pos_of_ne_zero ht, ?_⟩
  obtain ⟨i, hi⟩ := Function.ne_iff.mp hx
  exact Finset.sum_pos' (fun j _ => mul_self_nonneg (x j))
    ⟨i, Finset.mem_univ i, mul_self_pos.mpr hi⟩

section Words
variable {V I : Type*} [AddCommGroup V] [Module ℝ V]

/-- Span of the orbit through degree m, by the recursion in K-III.0b. -/
noncomputable def words (B : I → V →ₗ[ℝ] V) (u : V) : ℕ → Submodule ℝ V
  | 0 => Submodule.span ℝ {u}
  | m+1 => words B u m ⊔ ⨆ i, (words B u m).map (B i)

theorem wordCriterion [FiniteDimensional ℝ V] (B : I → V →ₗ[ℝ] V) :
    (∀ W : Submodule ℝ V, W ≠ ⊥ → (∀ i, W.map (B i) ≤ W) → W = ⊤) ↔
    ∀ u : V, u ≠ 0 → words B u (Module.finrank ℝ V - 1) = ⊤ := by
  constructor
  · intro irr u hu
    have step (m : ℕ) : words B u m ≤ words B u (m+1) := by
      rw [words.eq_2]
      exact le_sup_left
    have nz (m : ℕ) : words B u m ≠ ⊥ := by
      have e : u ∈ words B u 0 := by
        rw [words]
        exact Submodule.subset_span (by simp)
      have hm : u ∈ words B u m := (monotone_nat_of_le_succ step (Nat.zero_le m)) e
      intro h
      rw [h] at hm
      exact hu hm
    have growth (m : ℕ) (h : words B u m ≠ ⊤) :
        m+1 ≤ Module.finrank ℝ (words B u m) := by
      induction m with
      | zero => exact Nat.one_le_iff_ne_zero.mpr (mt Submodule.finrank_eq_zero.mp (nz 0))
      | succ m ih =>
        have hn : words B u m ≠ ⊤ := fun e => h (top_unique (e ▸ step m))
        have lt : words B u m < words B u (m+1) := by
          refine lt_of_le_of_ne (step m) fun he => hn (irr _ (nz m) ?_)
          intro i
          apply le_trans (le_iSup (fun j => (words B u m).map (B j)) i)
          apply le_trans (le_sup_right (a := words B u m))
          rw [← words, ← he]
        exact Nat.succ_le_of_lt (lt_of_le_of_lt (ih hn) (Submodule.finrank_lt_finrank_of_lt lt))
    by_contra h
    have ht := Submodule.finrank_lt h
    have hl := growth _ h
    omega
  · intro cyclic W hn inv
    obtain ⟨u, hu, nz⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hn
    have inc (m : ℕ) : words B u m ≤ W := by
      induction m with
      | zero => exact (Submodule.span_singleton_le_iff_mem u W).mpr hu
      | succ m ih =>
        rw [words]
        exact sup_le ih (iSup_le fun i => (Submodule.map_mono ih).trans (inv i))
    exact top_unique ((cyclic u nz) ▸ inc (Module.finrank ℝ V - 1))
end Words

theorem pinskerSmall {α : Type*} {l : Filter α} (L ε d t : α → ℝ)
    (he : ∀ i, 0 < ε i) (ht : ∀ i, 0 < t i) (hd : ∀ i, 0 ≤ d i)
    (pinsker : ∀ i, 2 * ε i ^ 2 * d i ^ 2 ≤ L i)
    (loss : Tendsto (fun i => L i / (ε i ^ 2 * t i ^ 2)) l (𝓝 0)) :
    Tendsto (fun i => d i / t i) l (𝓝 0) := by
  refine squeeze_zero (fun i => div_nonneg (hd i) (ht i).le) (g :=
    fun i => √(L i / (ε i ^ 2 * t i ^ 2))) (fun i => ?_) ?_
  · apply Real.le_sqrt_of_sq_le
    have h₁ := ht i
    have h₂ := he i
    field_simp
    nlinarith [pinsker i, mul_nonneg (sq_nonneg (ε i)) (sq_nonneg (d i))]
  · simpa using loss.sqrt

theorem compression {H : Matrix n n ℂ} (h : H.PosSemidef) (u v : n → ℂ) :
    ‖star u ⬝ᵥ H *ᵥ v‖ ^ 2 ≤
      (star u ⬝ᵥ H *ᵥ u).re * (star v ⬝ᵥ H *ᵥ v).re := by
  let A : Matrix n (Fin 2) ℂ := Matrix.of fun i => ![u i,v i]
  have hdet := (h.conjTranspose_mul_mul_same A).det_nonneg
  rw [Matrix.mul_assoc, Matrix.det_fin_two] at hdet
  change 0 ≤ (star u ⬝ᵥ H *ᵥ u) * (star v ⬝ᵥ H *ᵥ v) -
    (star u ⬝ᵥ H *ᵥ v) * (star v ⬝ᵥ H *ᵥ u) at hdet
  rw [← h.isHermitian.star_dotProduct_mulVec_comm u v] at hdet
  have hi := (Complex.nonneg_iff.mp (h.dotProduct_mulVec_nonneg u)).2.symm
  have hreal := (Complex.nonneg_iff.mp hdet).1
  simp only [Complex.sub_re, Complex.mul_re, hi, Complex.star_def, Complex.conj_re,
    Complex.conj_im] at hreal
  rw [Complex.sq_norm, Complex.normSq_apply]
  linarith

noncomputable def block (B : ℝ) (G X : Matrix n n ℂ) :=
  Matrix.fromBlocks ((B:ℂ) • G) X Xᴴ ((B:ℂ) • G)

noncomputable def energy (G : Matrix n n ℂ) (c : n → ℂ) := (star c ⬝ᵥ G *ᵥ c).re

theorem blockPair (B : ℝ) (G X : Matrix n n ℂ) (a b c d : n → ℂ) :
    star (Sum.elim a b) ⬝ᵥ (block B G X) *ᵥ Sum.elim c d =
      (B:ℂ)*(star a ⬝ᵥ G *ᵥ c) + (star a ⬝ᵥ X *ᵥ d) +
      (star (star c ⬝ᵥ X *ᵥ b) + (B:ℂ)*(star b ⬝ᵥ G *ᵥ d)) := by
  rw [show star (Sum.elim a b) = Sum.elim (star a) (star b) by funext i; cases i <;> rfl,
    block, fromBlocks_mulVec, sumElim_dotProduct_sumElim]
  simp only [show (Sum.elim c d) ∘ Sum.inl = c from rfl,
    show (Sum.elim c d) ∘ Sum.inr = d from rfl, dotProduct_add, smul_mulVec,
    dotProduct_smul, smul_eq_mul]
  rw [Matrix.star_dotProduct b (Xᴴ *ᵥ c), Matrix.star_mulVec, conjTranspose_conjTranspose,
    ← Matrix.dotProduct_mulVec]

theorem blockCriterion {B : ℝ} (hb : 0 ≤ B) {G : Matrix n n ℂ} (hg : G.PosSemidef)
    (X : Matrix n n ℂ) :
    (block B G X).PosSemidef ↔ ∀ c d : n → ℂ,
      ‖star c ⬝ᵥ X *ᵥ d‖ ≤ B * √(energy G c) * √(energy G d) := by
  have realQ := fun c => Complex.nonneg_iff.mp (hg.dotProduct_mulVec_nonneg c)
  constructor
  · intro h c d
    have hcd := compression h (Sum.elim c 0) (Sum.elim 0 d)
    simp [blockPair] at hcd
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow, mul_pow, Real.sq_sqrt (show 0 ≤ energy G c from (realQ c).1),
      Real.sq_sqrt (show 0 ≤ energy G d from (realQ d).1)]
    unfold energy
    linarith
  · intro h
    refine Matrix.posSemidef_iff_dotProduct_mulVec.mpr ⟨?_, fun x => ?_⟩
    · unfold Matrix.IsHermitian block
      rw [fromBlocks_conjTranspose]
      simp [hg.isHermitian.eq]
    · suffices ∀ c d, 0 ≤ star (Sum.elim c d) ⬝ᵥ block B G X *ᵥ Sum.elim c d by
        rw [show x = Sum.elim (x ∘ Sum.inl) (x ∘ Sum.inr) by funext i; cases i <;> rfl]
        apply this
      intro c d
      rw [blockPair, Complex.nonneg_iff]
      have hs := mul_nonneg hb (sq_nonneg (√(energy G c) - √(energy G d)))
      rw [sub_sq, Real.sq_sqrt (show 0 ≤ energy G c from (realQ c).1),
        Real.sq_sqrt (show 0 ≤ energy G d from (realQ d).1)] at hs
      have hl := (abs_le.mp ((Complex.abs_re_le_norm _).trans (h c d))).1
      unfold energy at hs hl
      simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
        Complex.star_def, Complex.conj_re, Complex.add_im, Complex.mul_im, Complex.conj_im,
        (realQ c).2.symm, (realQ d).2.symm]
      constructor <;> linarith

theorem nullColumn {B : ℝ} (hb : 0 ≤ B) {G X : Matrix n n ℂ} (hg : G.PosSemidef)
    (h : (block B G X).PosSemidef) (c d : n → ℂ) (hd : energy G d = 0) :
    star c ⬝ᵥ X *ᵥ d = 0 := by
  have e := (blockCriterion hb hg X).mp h c d
  simpa [hd] using e

theorem projectionDistance {H : Type*} [NormedAddCommGroup H] (J : H → H)
    (hj : Isometry J) (ξ p : H) (hp : J p = p) :
    1 / 2 * ‖ξ - J ξ‖ ≤ ‖ξ - p‖ := by
  have h := dist_triangle ξ p (J ξ)
  rw [dist_comm p, show dist (J ξ) p = dist ξ p by
    simpa [hp] using hj.dist_eq ξ p] at h
  simp only [dist_eq_norm] at h
  linarith

end LeanIV.Part3
end
