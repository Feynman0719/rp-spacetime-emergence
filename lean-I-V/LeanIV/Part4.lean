module
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum

public section
set_option autoImplicit false

namespace LeanIV.Part4
open Filter Topology Real
variable {ι : Type*}

def miss (s : ι → ι → Bool) (b : ι → Bool) (i j : ι) : ℝ :=
  if s i j = (b i ^^ b j) then 0 else 1

theorem starEdges (s : ι → ι → Bool) (loop : ∀ i, s i i = false) (i j : ι) :
    miss s (s i) i j = 0 := by simp [miss, loop]

theorem missNonneg (s : ι → ι → Bool) (b : ι → Bool) (i j : ι) :
    0 ≤ miss s b i j := by unfold miss; split <;> norm_num

variable [DecidableEq ι]
def charged (s : ι → ι → Bool) (b : ι → Bool) (i j k : ι) : ℝ :=
  miss s b j k - (if i = j then miss s b j k else 0) -
    (if i = k then miss s b j k else 0)

theorem triangleCharge (s : ι → ι → Bool) (loop : ∀ i, s i i = false)
    (sym : ∀ i j, s i j = s j i) (b : ι → Bool) (i j k : ι) :
    miss s (s i) j k ≤ charged s b i j k + charged s b j k i + charged s b k i j := by
  by_cases a : i = j
  · subst j
    by_cases e : i = k
    · subst k; simp [charged, miss, loop]
    simp [charged, miss, loop, e, Ne.symm e]
  by_cases c : j = k
  · subst k; simp [charged, miss, loop, a, Ne.symm a]
  by_cases d : k = i
  · subst k; simp [charged, miss, loop, a, Ne.symm a, sym j i]
  simp only [charged, ite_eq_right a, ite_eq_right c, ite_eq_right d, ite_eq_right (Ne.symm a),
    ite_eq_right (Ne.symm c), ite_eq_right (Ne.symm d), sub_zero]
  have n₁ := missNonneg s b j k
  have n₂ := missNonneg s b k i
  have n₃ := missNonneg s b i j
  have u : miss s (s i) j k ≤ 1 := by unfold miss; split <;> norm_num
  by_cases e : s j k = (b j ^^ b k)
  · by_cases f : s k i = (b k ^^ b i)
    · by_cases g : s i j = (b i ^^ b j)
      · have h : s j k = (s i j ^^ s i k) := by
          rw [e, g, sym i k, f]
          cases b i <;> cases b j <;> cases b k <;> rfl
        rw [show miss s (s i) j k = 0 from ite_eq_left h]
        linarith
      linarith [show miss s b i j = 1 from ite_eq_right g]
    linarith [show miss s b k i = 1 from ite_eq_right f]
  linarith [show miss s b j k = 1 from ite_eq_right e]

variable [Fintype ι]

omit [DecidableEq ι] in
theorem rotateSum (f : ι → ι → ι → ℝ) :
    (∑ i, ∑ j, ∑ k, f j k i) = ∑ i, ∑ j, ∑ k, f i j k := by
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.sum_comm]

noncomputable def errors (s : ι → ι → Bool) (b : ι → Bool) := ∑ i, ∑ j, miss s b i j
noncomputable def oddCount (s : ι → ι → Bool) := ∑ i, errors s (s i)

theorem chargeSum (s : ι → ι → Bool) (b : ι → Bool) :
    (∑ i, ∑ j, ∑ k, charged s b i j k) =
      ((Fintype.card ι : ℝ) - 2) * errors s b := by
  rw [← rotateSum, ← rotateSum (fun i j k => charged s b j k i)]
  simp only [errors, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  simp [charged, Finset.sum_sub_distrib]
  ring

theorem countBounds (s : ι → ι → Bool) (loop : ∀ i, s i i = false)
    (sym : ∀ i j, s i j = s j i) (b : ι → Bool) (opt : ∀ c, errors s b ≤ errors s c) :
    (Fintype.card ι : ℝ) * errors s b ≤ oddCount s ∧
      oddCount s ≤ 3 * ((Fintype.card ι : ℝ) - 2) * errors s b := by
  constructor
  · simpa [oddCount] using
      Finset.sum_le_sum (s := Finset.univ) (fun i _ => opt (s i))
  · have h := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
      Finset.sum_le_sum (s := Finset.univ) fun j _ =>
      Finset.sum_le_sum (s := Finset.univ) fun k _ => triangleCharge s loop sym b i j k
    simp only [Finset.sum_add_distrib] at h
    rw [rotateSum (fun i j k => charged s b j k i), rotateSum (charged s b),
      chargeSum] at h
    unfold oddCount errors
    unfold errors at h
    linarith

theorem cycleRatios (s : ι → ι → Bool) (loop : ∀ i, s i i = false)
    (sym : ∀ i j, s i j = s j i) (b : ι → Bool) (opt : ∀ c, errors s b ≤ errors s c)
    (hn : 2 < (Fintype.card ι : ℝ)) :
    let n : ℝ := Fintype.card ι
    let p := errors s b / (n * (n-1))
    let q := oddCount s / (n * (n-1) * (n-2))
    q/3 ≤ p ∧ p ≤ (n-2)*q/n := by
  obtain ⟨h₁,h₂⟩ := countBounds s loop sym b opt
  have a : 0 < (Fintype.card ι : ℝ) := by linarith
  have c : 0 < (Fintype.card ι : ℝ) - 1 := by linarith
  have d : 0 < (Fintype.card ι : ℝ) - 2 := by linarith
  dsimp only
  constructor <;> field_simp <;> linarith



noncomputable def clipped (x : ℝ) := sin (min x (π/2))
noncomputable def defect (a x : ℝ) := clipped (2 * (a + arcsin x))

theorem atThreshold : HasDerivAt clipped 0 (π/2) := by
  have h : HasDerivAt sin 0 (π/2) := by simpa using hasDerivAt_sin (π/2)
  apply hasDerivAt_iff_tendsto_slope_zero.mpr
  refine squeeze_zero_norm (fun t => ?_) (by simpa only [norm_zero] using
    h.tendsto_slope_zero.norm)
  dsimp only [clipped]
  rw [min_self]
  rcases le_total (π/2+t) (π/2) with ht|ht
  · rw [min_eq_left ht]
  · rw [min_eq_right ht, sub_self, smul_zero, norm_zero]
    exact norm_nonneg _

theorem derivativeBound {a s : ℝ} (ha : 0 ≤ a) (hs : 0 ≤ s) (hu : s ≤ 1) :
    ∃ v ∈ Set.Icc (0:ℝ) 2, HasDerivAt (defect a) v s := by
  let f := fun x => 2 * (a + arcsin x)
  have hf : Continuous f := by unfold f; fun_prop
  by_cases h : π/2 < f s
  · refine ⟨0, ⟨le_rfl, by norm_num⟩, (hasDerivAt_const s (sin (π/2))).congr_of_eventuallyEq ?_⟩
    filter_upwards [hf.continuousAt.eventually (lt_mem_nhds h)] with x hx
    exact congrArg sin (min_eq_right (le_of_lt hx))
  have small := le_of_not_gt h
  have hs1 : s < 1 := by
    apply lt_of_le_of_ne hu
    intro he
    simp [f, he] at small
    linarith [pi_pos]
  have hd : HasDerivAt f (2 * (1 / √(1 - s^2))) s :=
    (((hasDerivAt_arcsin (by linarith : s ≠ -1) hs1.ne).const_add a).const_mul 2)
  rcases small.eq_or_lt with he|lt
  · have hz : HasDerivAt clipped 0 (f s) := he.symm ▸ atThreshold
    refine ⟨0, ⟨le_rfl, by norm_num⟩, ?_⟩
    have hz' := hz.comp s hd
    rw [zero_mul] at hz'
    exact hz'
  have hsin : HasDerivAt clipped (cos (f s)) (f s) := by
    apply (hasDerivAt_sin (f s)).congr_of_eventuallyEq
    filter_upwards [gt_mem_nhds lt] with x hx
    exact congrArg sin (min_eq_left (le_of_lt hx))
  refine ⟨_, ⟨?_, ?_⟩, hsin.comp s hd⟩
  · have hv := arcsin_nonneg.mpr hs
    have hc : 0 ≤ cos (f s) :=
      cos_nonneg_of_mem_Icc ⟨by unfold f; linarith [pi_pos], lt.le⟩
    positivity
  · have hv := arcsin_nonneg.mpr hs
    have hc := cos_le_cos_of_nonneg_of_le_pi hv
      (show f s ≤ π by linarith [pi_pos]) (by unfold f; linarith)
    rw [cos_arcsin] at hc
    have hp : 0 < √(1 - s^2) := sqrt_pos.mpr (by nlinarith)
    field_simp
    linarith

noncomputable def slopeRatio (b ω t : ℝ) :=
  defect 0 (b/ω * |sin (ω*t)|) / t

theorem shortTime {ω : ℝ} (b : ℝ) (hw : 0 < ω) :
    Tendsto (slopeRatio b ω) (𝓝[>] 0) (𝓝 (2*b)) := by
  let g := fun t => b/ω * sin (ω*t)
  have dg : HasDerivAt g b 0 := by
    have hh := (((hasDerivAt_id' (0:ℝ)).const_mul ω).sin).const_mul (b/ω)
    simpa [g, hw.ne'] using hh
  have gz : g 0 = 0 := by simp [g]
  have da : HasDerivAt arcsin 1 (g 0) := by
    rw [gz]
    simpa using (hasDerivAt_arcsin (by norm_num : (0:ℝ) ≠ -1) (by norm_num))
  have dh := (da.comp 0 dg).const_mul 2
  have hs : HasDerivAt (fun t => sin (2 * arcsin (g t))) (2*b) 0 := by
    simpa [Function.comp_def, gz] using dh.sin
  apply (((hs.tendsto_slope_zero).mono_left (nhdsGT_le_nhdsNE 0))).congr'
  have ha : ∀ᶠ t in 𝓝[>] (0:ℝ), 2 * arcsin (g t) < π/2 :=
    (dh.continuousAt.eventually (gt_mem_nhds (by simp [gz, pi_pos] :
      2 * (arcsin ∘ g) 0 < π/2))).filter_mono nhdsWithin_le_nhds
  filter_upwards [ha, self_mem_nhdsWithin,
    (gt_mem_nhds (div_pos pi_pos hw)).filter_mono nhdsWithin_le_nhds] with t ht tp tb
  have hn := sin_nonneg_of_nonneg_of_le_pi (mul_nonneg hw.le (le_of_lt tp))
    (by rw [mul_comm]; exact ((lt_div_iff₀ hw).mp tb).le)
  simp only [slopeRatio, defect, clipped, abs_of_nonneg hn, zero_add, gz, arcsin_zero,
    mul_zero, sin_zero, sub_zero, smul_eq_mul, div_eq_inv_mul]
  simp only [g, div_eq_inv_mul] at ht ⊢
  rw [min_eq_left ht.le]

theorem highFrequency {ω : ℕ → ℝ} (b t : ℝ) (hb : 0 < b) (_ht : 0 < t)
    (hw : ∀ i, 0 < ω i) (hinf : Tendsto ω atTop atTop) :
    Tendsto (fun i => slopeRatio b (ω i) t) atTop (𝓝 0) := by
  have h : Tendsto (fun i => b/ω i * |sin (ω i*t)|) atTop (𝓝 0) := by
    refine squeeze_zero (fun i => mul_nonneg (div_pos hb (hw i)).le (abs_nonneg _))
      (fun i => mul_le_of_le_one_right (div_pos hb (hw i)).le (abs_sin_le_one _))
      (tendsto_const_nhds.div_atTop hinf)
  have hc : Continuous (fun x => defect 0 x / t) := by unfold defect clipped; fun_prop
  have he : defect 0 0 / t = 0 := by simp [defect, clipped, min_eq_left (half_pos pi_pos).le]
  rw [← he]
  exact (hc.tendsto _).comp h

theorem iteratedLimits {ω : ℕ → ℝ} {b : ℝ} (hb : 0 < b)
    (hw : ∀ i, 0 < ω i) (hinf : Tendsto ω atTop atTop) :
    (∀ i, Tendsto (slopeRatio b (ω i)) (𝓝[>] 0) (𝓝 (2*b))) ∧
    Tendsto (fun _ : ℕ => 2*b) atTop (𝓝 (2*b)) ∧
    (∀ t > 0, Tendsto (fun i => slopeRatio b (ω i) t) atTop (𝓝 0)) ∧
    Tendsto (fun _ : ℝ => (0:ℝ)) (𝓝[>] 0) (𝓝 0) ∧ 2*b ≠ 0 :=
  ⟨fun i => shortTime b (hw i), tendsto_const_nhds,
    fun t ht => highFrequency b t hb ht hw hinf, tendsto_const_nhds, by positivity⟩

end LeanIV.Part4
end
