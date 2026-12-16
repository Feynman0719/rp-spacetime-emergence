module
public import Mathlib.Topology.Algebra.Polynomial
public import Mathlib.Analysis.PSeries
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.IntervalCases

public section
set_option autoImplicit false

/-! Polynomial and angular steps for Part I. -/
namespace LeanIV.Part1
open Filter

theorem subtractions (E x : ℝ) (hx : 0 < x) (m : ℕ) :
    1/(E^2+x) - ∑ j ∈ Finset.range m, (1-x)^j/(1+E^2)^(j+1) =
    (1-x)^m/((1+E^2)^m * (E^2+x)) := by
  have h1 : 0 < 1+E^2 := by positivity
  have h2 : 0 < E^2+x := by positivity
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, ← sub_sub, ih, pow_succ, pow_succ, pow_succ]
    field_simp
    ring

theorem oddPartZero (p : Polynomial ℝ) (ho : ∀ x, p.eval (-x) = -p.eval x)
    (C : ℝ) (hb : ∀ᶠ x in atTop, ‖p.eval x‖ ≤ C) : p = 0 := by
  have hd : p.degree ≤ 0 := by
    by_contra! h
    have ht : Tendsto (fun x : ℝ => ‖p.eval x‖) atTop atTop :=
      p.tendsto_norm_atTop h (z := fun x : ℝ => x) tendsto_norm_atTop_atTop
    obtain ⟨x,hx,hx'⟩ := (hb.and (ht.eventually (eventually_gt_atTop C))).exists
    exact hx.not_gt hx'
  have h0 := ho 0
  rw [neg_zero] at h0
  have hz : p.coeff 0 = 0 := by
    rw [Polynomial.coeff_zero_eq_eval_zero]
    linarith
  rw [Polynomial.eq_C_of_degree_le_zero hd, hz, map_zero]

theorem complexDenominator (q : ℂ) (s : ℝ) :
    (‖q‖^2+s)*|q.re| ≤ ‖q^2+(s:ℂ)‖ * ‖q‖ := by
  have ident : (‖q^2+(s:ℂ)‖ * ‖q‖)^2 - ((‖q‖^2+s)*|q.re|)^2 =
      (q.im * (‖q‖^2-s))^2 := by
    rw [mul_pow, mul_pow, sq_abs]
    simp only [Complex.sq_norm, Complex.normSq_apply]
    simp only [sq, Complex.add_re, Complex.add_im,
      Complex.ofReal_re, Complex.ofReal_im, Complex.mul_re, Complex.mul_im]
    ring
  exact le_of_sq_le_sq (by linarith [sq_nonneg (q.im * (‖q‖^2-s))]) (by positivity)

theorem stieltjesFactor (q : ℂ) (s : ℝ) (hs : 0 ≤ s) (hq : q.re ≠ 0) :
    ‖(q^2+(s:ℂ))⁻¹‖ ≤ (1/(‖q‖^2+s)) * (‖q‖/|q.re|) := by
  have hn : 0 < ‖q‖ := norm_pos_iff.mpr (fun h => hq (by rw [h]; rfl))
  have hp : 0 < |q.re| := abs_pos.mpr hq
  have hd := complexDenominator q s
  have he : 0 < ‖q^2+(s:ℂ)‖ := pos_of_mul_pos_left
    (lt_of_lt_of_le (by positivity) hd) hn.le
  rw [norm_inv]
  field_simp
  nlinarith

/-- Cartesian components of the two chart vectors after polar substitution. -/
noncomputable def chartX (R θ : ℝ) : ℂ :=
  ⟨(R+R⁻¹)*Real.cos θ/2, (R-R⁻¹)*Real.sin θ/2⟩
noncomputable def chartY (R θ : ℝ) : ℂ :=
  ⟨(R+R⁻¹)*Real.sin θ/2, -(R-R⁻¹)*Real.cos θ/2⟩

theorem angleRatio (R θ : ℝ) (hr : 0 < R) (hs : Real.sin (2*θ) ≠ 0) :
    let q := chartY R θ / chartX R θ
    q.re ≠ 0 ∧ ‖q‖ / |q.re| =
      Real.sqrt (1 + (R^2-(R⁻¹)^2)^2/(4*Real.sin (2*θ)^2)) := by
  let X := chartX R θ
  let Y := chartY R θ
  let q := Y/X
  have hre : Y.re * X.re + Y.im * X.im = Real.sin (2*θ)/2 := by
    simp only [X,Y,chartX,chartY,Real.sin_two_mul]
    field_simp
    ring
  have him : Y.im * X.re - Y.re * X.im = -(R^2-(R⁻¹)^2)/4 := by
    simp only [X,Y,chartX,chartY]
    linear_combination -(R + R⁻¹) * (R - R⁻¹) / 4 * Real.sin_sq_add_cos_sq θ
  have hn : X ≠ 0 := by
    intro h
    rw [h] at hre
    simp at hre
    exact hs (by linarith)
  have hd := (Complex.normSq_pos.mpr hn).ne'
  have re : q.re = Real.sin (2*θ)/2 / Complex.normSq X := by
    rw [← hre, add_div]; exact Complex.div_re Y X
  have im : q.im = -(R^2-(R⁻¹)^2)/4 / Complex.normSq X := by
    rw [← him, sub_div]; exact Complex.div_im Y X
  have hne : q.re ≠ 0 := by rw [re]; exact div_ne_zero (div_ne_zero hs (by norm_num)) hd
  change q.re ≠ 0 ∧ ‖q‖ / |q.re| = _
  refine ⟨hne, ?_⟩
  symm
  apply (Real.sqrt_eq_iff_mul_self_eq_of_pos (div_pos (norm_pos_iff.mpr
    (show q ≠ 0 from fun h => hne (by rw [h]; rfl))) (abs_pos.mpr hne))).mpr
  rw [← sq, div_pow, sq_abs, Complex.sq_norm, Complex.normSq_apply, re, im]
  field_simp
  ring

theorem angularMode (j : ℤ) (β : ℝ) (hj : |j| ≤ 2)
    (hβ : Real.sin (2*β) ≠ 0)
    (inv : Complex.exp (((j:ℝ)*(2*β) : ℝ) * Complex.I) = 1) : j = 0 := by
  have hc := congrArg Complex.re inv
  rw [Complex.exp_ofReal_mul_I_re, Complex.one_re] at hc
  obtain ⟨lo,hi⟩ := abs_le.mp hj
  have hcos : Real.cos (2*β) ≠ 1 := fun h => hβ (by nlinarith [Real.sin_sq_add_cos_sq (2*β)])
  have hd : Real.cos (2*(2*β)) ≠ 1 := by
    rw [Real.cos_two_mul]
    exact fun h => hβ (by nlinarith [Real.sin_sq_add_cos_sq (2*β)])
  interval_cases j <;> norm_num [neg_mul,Real.cos_neg] at hc ⊢ <;> contradiction

theorem carlemanFast (M : ℕ → ℝ) {c r : ℝ} (hc : 0 < c) (hr : 1 < r)
    (h : ∀ n, c*r^n ≤ M n) : Summable (fun n => 1 / M n) := by
  have hp := lt_trans zero_lt_one hr
  have hg := (summable_geometric_of_lt_one (inv_nonneg.mpr hp.le)
    (inv_lt_one_of_one_lt₀ hr)).mul_left (1/c)
  apply Summable.of_nonneg_of_le _ _ hg
  · intro i
    exact one_div_nonneg.mpr ((show 0 ≤ c*r^i by positivity).trans (h i))
  · intro i
    change 1 / M i ≤ 1/c * (r⁻¹)^i
    rw [inv_pow, one_div, one_div, ← mul_inv]
    exact inv_anti₀ (by positivity) (h i)

theorem carlemanLinear (M : ℕ → ℝ) {c : ℝ} (hc : 0 < c)
    (hm : ∀ n, 0 < M n) (h : ∀ n : ℕ, 0 < n → M n ≤ c*n) :
    ¬ Summable (fun n => 1/M n) := by
  intro hs
  have hd : Summable (fun n : ℕ => 1/(n:ℝ)^1) := by
    apply Summable.of_nonneg_of_le (fun n => by positivity) _ (hs.mul_left c)
    intro n
    by_cases hn : n = 0
    · subst n; simp; exact div_nonneg hc.le (hm 0).le
    have hpos : 0 < (n:ℝ) := by exact_mod_cast Nat.pos_of_ne_zero hn
    have hmn := hm n
    rw [pow_one]
    field_simp
    simpa only [mul_comm] using h n (Nat.pos_of_ne_zero hn)
  exact (lt_irrefl 1) (Real.summable_one_div_nat_pow.mp hd)

/-- Tail in the weighted atom interpolation of I.3. -/
theorem interpolationTail :
    Summable (fun m : ℕ => Real.exp (-2*(m:ℝ)^2 + 2*m)) := by
  have h := summable_geometric_of_lt_one (Real.exp_pos (-1)).le
    (Real.exp_lt_one_iff.mpr (by norm_num))
  refine Summable.of_nonneg_of_le (fun i => (Real.exp_pos _).le) ?_ (h.mul_left (Real.exp 1))
  intro i
  change Real.exp _ ≤ Real.exp 1 * Real.exp (-1)^i
  rw [← Real.exp_nat_mul, ← Real.exp_add, Real.exp_le_exp]
  have e : (i:ℝ) ≤ (i:ℝ)^2 := by exact_mod_cast Nat.le_self_pow (by decide) i
  by_cases hh : i ≤ 1
  · have a : (i:ℝ) ≤ 1 := by exact_mod_cast hh
    linarith
  · have a : (2:ℝ) ≤ i := by exact_mod_cast (show 2 ≤ i by omega)
    nlinarith

theorem nearestAtom {j m : ℝ} (hj : 1 ≤ j) (hm : |m - j/4| ≤ 1/2) :
    j/8 - 1/(2*j) ≤ m - 2*m^2/j := by
  have hp : 0 < j := by linarith
  field_simp
  nlinarith [sq_abs (m-j/4), pow_le_pow_left₀ (abs_nonneg _) hm 2]
end LeanIV.Part1
end
