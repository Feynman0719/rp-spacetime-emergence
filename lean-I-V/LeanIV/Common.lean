module
public import Mathlib.Analysis.SpecialFunctions.ContinuousFunctionalCalculus.Rpow.Order
public import Mathlib.Analysis.CStarAlgebra.ContinuousFunctionalCalculus.Order
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Analysis.CStarAlgebra.ContinuousLinearMap
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.FieldSimp

public import Mathlib.Topology.MetricSpace.HausdorffDistance

public section
set_option autoImplicit false

/-! Common results. The algebraic and metric inputs are local hypotheses. -/
namespace LeanIV
open Set

theorem compactTests {X I : Type*} [TopologicalSpace X] {K : Set X}
    (hk : IsCompact K) (C : I → Set X) (hc : ∀ i, IsClosed (C i))
    (hf : ∀ s : Finset I, ∃ x ∈ K, ∀ i ∈ s, x ∈ C i) :
    ∃ x ∈ K, ∀ i, x ∈ C i := by
  have h := hk.inter_iInter_nonempty C hc (fun s => by
    obtain ⟨x,hx,hs⟩ := hf s
    exact ⟨x,hx,mem_iInter₂.mpr hs⟩)
  obtain ⟨x,hx,hc'⟩ := h
  exact ⟨x,hx,mem_iInter.mp hc'⟩

theorem compactTolerance {X I : Type*} [TopologicalSpace X] {K : Set X}
    (hk : IsCompact K) (d : I → X → ℝ) (hn : ∀ i x, 0 ≤ d i x)
    (hc : ∀ i r, IsClosed {x | d i x ≤ r})
    (hf : ∀ s : Finset I, ∀ ε : ℝ, 0 < ε → ∃ x ∈ K, ∀ i ∈ s, d i x ≤ ε) :
    ∃ x ∈ K, ∀ i, d i x = 0 := by
  classical
  let C := fun z : I × {r : ℝ // 0 < r} => {x | d z.1 x ≤ z.2.val}
  have h : ∀ s : Finset (I × {r : ℝ // 0 < r}), ∃ x ∈ K, ∀ z ∈ s, x ∈ C z := by
    intro s
    by_cases h : s.Nonempty
    · obtain ⟨z,hz,hmin⟩ := s.exists_min_image (fun w => w.2.val) h
      obtain ⟨x,hx,ht⟩ := hf (s.image Prod.fst) z.2.val z.2.property
      exact ⟨x,hx,fun w hw => (ht w.1 (Finset.mem_image_of_mem _ hw)).trans (hmin w hw)⟩
    · obtain ⟨x,hx,_⟩ := hf ∅ 1 one_pos
      exact ⟨x,hx,fun w hw => (h ⟨w,hw⟩).elim⟩
  obtain ⟨x,hx,ht⟩ := compactTests hk C (fun z => hc _ _) h
  refine ⟨x,hx,fun i => le_antisymm ?_ (hn i x)⟩
  exact le_of_forall_pos_le_add fun ε hε => by simpa using (show d i x ≤ ε from ht (i,⟨ε,hε⟩))

section Gram
variable {A : Type*} [CStarAlgebra A] [PartialOrder A] [StarOrderedRing A]

theorem rootShift {a b : A} (ha : 0 ≤ a) (hb : 0 ≤ b) {δ : ℝ} (h : ‖a-b‖ ≤ δ) :
    CFC.sqrt a - CFC.sqrt b ≤ algebraMap ℝ A (Real.sqrt δ) := by
  have hd := (norm_nonneg _).trans h
  have hd' := (IsSelfAdjoint.of_nonneg ha).sub (IsSelfAdjoint.of_nonneg hb)
  have hu : a - b ≤ algebraMap ℝ A δ :=
    (IsSelfAdjoint.le_algebraMap_norm_self _ hd').trans (algebraMap_mono A h)
  let r := algebraMap ℝ A (Real.sqrt δ)
  have hr : 0 ≤ r := by
    simpa [r] using (algebraMap_mono A (Real.sqrt_nonneg δ))
  have hsq : r*r = algebraMap ℝ A δ := by
    dsimp [r]
    rw [← map_mul, Real.mul_self_sqrt hd]
  have hc : CFC.sqrt b * r = r * CFC.sqrt b :=
    (Algebra.commutes (Real.sqrt δ) (CFC.sqrt b)).symm
  have hp : 0 ≤ r * CFC.sqrt b := by
    rw [show r = algebraMap ℝ A (Real.sqrt δ) from rfl, ← Algebra.smul_def]
    exact smul_nonneg (Real.sqrt_nonneg _) (CFC.sqrt_nonneg b)
  have hu' : a ≤ (r+CFC.sqrt b)^2 := by
    rw [sq, add_mul, mul_add, mul_add, hsq, hc, ← sq, CFC.sq_sqrt b hb]
    exact (sub_le_iff_le_add.mp hu).trans (add_le_add (le_add_of_nonneg_right hp)
      (le_add_of_nonneg_left hp))
  have hroot := CFC.sqrt_le_sqrt _ _ hu'
  rw [CFC.sqrt_sq _ (add_nonneg hr (CFC.sqrt_nonneg _))] at hroot
  exact sub_le_iff_le_add.mpr hroot

theorem gramRoot {a b : A} (ha : 0 ≤ a) (hb : 0 ≤ b) {δ : ℝ} (h : ‖a-b‖ ≤ δ) :
    ‖CFC.sqrt a - CFC.sqrt b‖ ≤ Real.sqrt δ := by
  nontriviality A
  have hs := (IsSelfAdjoint.of_nonneg (CFC.sqrt_nonneg a)).sub
    (IsSelfAdjoint.of_nonneg (CFC.sqrt_nonneg b))
  rcases CStarAlgebra.norm_or_neg_norm_mem_spectrum _ hs with h1|h2
  · exact (le_algebraMap_iff_spectrum_le hs).mp (rootShift ha hb h) _ h1
  · have hl : algebraMap ℝ A (-Real.sqrt δ) ≤ CFC.sqrt a - CFC.sqrt b := by
      rw [map_neg, neg_le, neg_sub]
      exact rootShift hb ha (by rwa [norm_sub_rev])
    exact neg_le_neg_iff.mp ((algebraMap_le_iff_le_spectrum hs).mp hl _ h2)

theorem gramVector {E : Type*} [NormedAddCommGroup E] [Module A E] [IsBoundedSMul A E]
    {a b : A} (ha : 0 ≤ a) (hb : 0 ≤ b) {δ : ℝ} (h : ‖a-b‖ ≤ δ) (c : E) :
    ‖CFC.sqrt a • c - CFC.sqrt b • c‖ ≤ Real.sqrt δ * ‖c‖ := by
  rw [← sub_smul]
  exact (norm_smul_le _ _).trans (mul_le_mul_of_nonneg_right (gramRoot ha hb h) (norm_nonneg _))
end Gram

theorem optimalBinary {S : Set ℝ} {d s : ℝ} (dual : IsLUB (abs '' S) d)
    (swap : ∀ x ∈ S, -x ∈ S) (hs : 0 < s) :
    IsLUB ((fun x => (1+s*x)/2) '' S) ((1+s*d)/2) := by
  constructor
  · rintro _ ⟨x,hx,rfl⟩
    have h := (le_abs_self x).trans (dual.1 (mem_image_of_mem _ hx))
    dsimp
    nlinarith
  · intro b hb
    have ht : d ≤ (2*b-1)/s := by
      apply dual.2
      rintro _ ⟨x,hx,rfl⟩
      rw [le_div_iff₀ hs]
      have up : (1+s*x)/2 ≤ b := hb (mem_image_of_mem _ hx)
      have dn : (1+s*(-x))/2 ≤ b := hb (mem_image_of_mem _ (swap _ hx))
      rcases le_total x 0 with h|h
      · rw [abs_of_nonpos h]; nlinarith
      · rw [abs_of_nonneg h]; nlinarith
    linarith [(le_div_iff₀ hs).mp ht]

/-- The intermediate radius comes from the contraction bound. -/
theorem composition (d : ℝ → ℝ) {t u : ℝ} (ht : 0 ≤ d t)
    (step : ∀ r : ℝ, d u < r → d (t+u) ≤ r + d t * (1+r)) :
    1 + d (t+u) ≤ (1+d t)*(1+d u) := by
  apply le_of_forall_pos_le_add
  intro ε he
  have h := step (d u + ε/(1+d t)) (lt_add_of_pos_right _ (div_pos he (by linarith)))
  have hp : 0 < 1+d t := by linarith
  linarith [div_mul_cancel₀ ε hp.ne']


open Metric

/-- Work on the real self-adjoint space. No nearest point is required. -/
theorem composeSubspace {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (N : Submodule ℝ E) (α : ℝ → E →ₗ[ℝ] E) (d : ℝ → ℝ)
    (radius : ∀ t, IsLUB ((fun x => infDist (α t x) (N : Set E)) ''
      {x | x ∈ N ∧ ‖x‖ ≤ 1}) (d t))
    (con : ∀ t x, ‖α t x‖ ≤ ‖x‖) (t u : ℝ)
    (flow : ∀ x, α (t+u) x = α t (α u x)) :
    1+d (t+u) ≤ (1+d t)*(1+d u) := by
  have bound (s : ℝ) (x : E) (hx : x ∈ N) (h : ‖x‖ ≤ 1) :
      infDist (α s x) (N : Set E) ≤ d s := (radius s).1 ⟨x,⟨hx,h⟩,rfl⟩
  have pos (s : ℝ) : 0 ≤ d s :=
    infDist_nonneg.trans (bound s 0 N.zero_mem (by simp))
  apply composition d (pos t)
  intro r hr
  have hp : 0 < 1+r := by linarith [pos u]
  apply (radius (t+u)).2
  rintro _ ⟨x,⟨hx,hx'⟩,rfl⟩
  obtain ⟨y,hy,hd⟩ := (infDist_lt_iff N.nonempty).mp ((bound u x hx hx').trans_lt hr)
  have hy' : ‖y‖ ≤ 1+r := by
    have hh := norm_sub_norm_le (α u x) y
    rw [dist_eq_norm] at hd
    linarith [con u x, norm_sub_rev y (α u x), norm_sub_norm_le y (α u x)]
  have by' := bound t ((1+r)⁻¹ • y) (N.smul_mem _ hy) (by
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hp), inv_mul_le_iff₀ hp]
    simpa using hy')
  have hscale : infDist (α t y) (N : Set E) ≤ d t * (1+r) := by
    rw [← div_le_iff₀ hp]
    refine le_trans ?_ by'
    apply (le_infDist N.nonempty).mpr
    intro z hz
    rw [div_le_iff₀ hp, map_smul, mul_comm, dist_eq_norm, ← Real.norm_of_nonneg hp.le,
      ← norm_smul, Real.norm_of_nonneg hp.le, smul_sub, smul_inv_smul₀ hp.ne', ← dist_eq_norm]
    exact infDist_le_dist_of_mem (N.smul_mem _ hz)
  dsimp only
  rw [flow]
  have hdiff : dist (α t (α u x)) (α t y) ≤ r := by
    rw [dist_eq_norm, ← map_sub]
    exact (con t _).trans (by rw [← dist_eq_norm]; exact hd.le)
  exact (infDist_le_infDist_add_dist (y := α t y)).trans (by linarith)

theorem propagate (d : ℝ → ℝ) (zero : d 0 = 0) (pos : ∀ t, 0 ≤ t → 0 ≤ d t)
    (compose : ∀ t u, 0 ≤ t → 0 ≤ u → 1+d (t+u) ≤ (1+d t)*(1+d u))
    {t T : ℝ} (ht : 0 < t) (m : ℕ) (hm : m*t ≤ T) :
    d (m*t) ≤ Real.exp (T*d t/t) - 1 := by
  have hdt := pos t ht.le
  have it : ∀ n : ℕ, 1 + d (n*t) ≤ (1+d t)^n := by
    intro n
    induction n with
    | zero => simp [zero]
    | succ n ih =>
      rw [Nat.cast_succ,add_mul,one_mul,pow_succ]
      exact (compose _ _ (by positivity) ht.le).trans
        (mul_le_mul_of_nonneg_right ih (by positivity))
  have h1 : 1 + d t ≤ Real.exp (d t) := by linarith [Real.add_one_le_exp (d t)]
  have h2 := (it m).trans (pow_le_pow_left₀ (by positivity) h1 m)
  rw [← Real.exp_nat_mul] at h2
  have h3 : (m:ℝ)*d t ≤ T*d t/t := by
    rw [le_div_iff₀ ht, mul_right_comm]
    exact mul_le_mul_of_nonneg_right hm hdt
  linarith [Real.exp_le_exp.mpr h3]

def contact (i j k l : ℕ) : ℝ :=
  if (i=1 ∧ j=1 ∧ k=2 ∧ l=2) ∨ (i=2 ∧ j=2 ∧ k=1 ∧ l=1) then 1 else 0

theorem contactReverse (i j k l : ℕ) : contact i j k l = contact l k j i := by
  unfold contact
  split_ifs <;> first | rfl | solve_by_elim | grind

theorem contactGap (base lam integral : ℝ) :
    (base + lam*contact 1 1 2 2*integral) - (base + lam*contact 1 2 1 2*integral) =
      lam*integral := by norm_num [contact]

end LeanIV
end
