import LocalVI.Exterior

/-! Hilbert-space form of the two semidefinite tests.
Each dense set below can be the linear combinations from a single cyclic list. -/
noncomputable section
namespace LocalVI.Blocks
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
open LocalVI.Exterior

def budget (X : Op H) (C : ℝ) (v w : H) : ℝ :=
  C * ‖v‖^2 + 2 * (inner ℂ v (X w)).re + C * ‖w‖^2

def residual (y : H) (u : ℝ) (v : H) : ℝ :=
  ‖v‖^2 + 2 * (inner ℂ v y).re + u

theorem residual_equiv (y : H) (u : ℝ) :
    (∀ v, 0 ≤ residual y u v) ↔ ‖y‖^2 ≤ u := by
  have h (v : H) : ‖v+y‖^2 = ‖v‖^2 + 2 * (inner ℂ v y).re + ‖y‖^2 :=
    norm_add_sq (𝕜 := ℂ) v y
  unfold residual
  constructor
  · intro hp
    have hz := h (-y)
    rw [neg_add_cancel, norm_zero] at hz
    linarith [hp (-y)]
  · intro hy v
    linarith [h v, sq_nonneg ‖v+y‖]

theorem budget_equiv (X : Op H) {C : ℝ} (hp : 0 < C) :
    (∀ v w, 0 ≤ budget X C v w) ↔ ‖X‖ ≤ C := by
  unfold budget
  constructor
  · intro h
    refine X.opNorm_le_bound hp.le ?_
    intro w
    have ht := h (-(X w)) ((C : ℂ) • w)
    have hs : (inner ℂ (X w) (X w)).re = ‖X w‖^2 := inner_self_eq_norm_sq (𝕜 := ℂ) (X w)
    rw [map_smul, norm_neg, norm_smul, Complex.norm_real, Real.norm_eq_abs,
      abs_of_pos hp, inner_neg_left, inner_smul_right, Complex.neg_re,
      Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, hs, zero_mul, sub_zero] at ht
    have hu : ‖X w‖^2 ≤ (C*‖w‖)^2 := by
      apply le_of_mul_le_mul_left _ hp
      linarith only [ht]
    nlinarith [norm_nonneg (X w), show 0 ≤ C*‖w‖ by positivity]
  · intro h v w
    have hh : -(inner ℂ v (X w)).re ≤ ‖v‖ * (C * ‖w‖) := calc
      _ ≤ |(inner ℂ v (X w)).re| := neg_le_abs _
      _ ≤ ‖inner ℂ v (X w)‖ := Complex.abs_re_le_norm _
      _ ≤ ‖v‖ * ‖X w‖ := norm_inner_le_norm _ _
      _ ≤ _ := mul_le_mul_of_nonneg_left ((X.le_opNorm w).trans
          (mul_le_mul_of_nonneg_right h (norm_nonneg _))) (norm_nonneg _)
    nlinarith [mul_nonneg hp.le (sq_nonneg (‖v‖ - ‖w‖))]

theorem dense_forms (X : Op H) (C : ℝ) (y : H) (u : ℝ)
    {S : Set H} (hd : Dense S)
    (hb : ∀ v ∈ S, ∀ w ∈ S, 0 ≤ budget X C v w)
    (hr : ∀ v ∈ S, 0 ≤ residual y u v) (hp : 0 < C) :
    ‖X‖ ≤ C ∧ ‖y‖^2 ≤ u := by
  have dense_nonneg {f : H → ℝ} (hf : Continuous f) (h : ∀ w ∈ S, 0 ≤ f w) :
      ∀ w, 0 ≤ f w := by
    intro w
    exact closure_minimal (fun z hz => h z hz)
      (isClosed_le continuous_const hf) (hd w)
  constructor
  · apply (budget_equiv X hp).mp
    intro v w
    have hv : Continuous (fun z => budget X C z w) := by unfold budget; fun_prop
    refine dense_nonneg hv ?_ v
    intro z hz
    have hw : Continuous (fun a => budget X C z a) := by unfold budget; fun_prop
    exact dense_nonneg hw (hb z hz) w
  · apply (residual_equiv y u).mp
    exact dense_nonneg (by unfold residual; fun_prop) hr

variable [CompleteSpace H]

theorem commutes_from_one_list (X a : Op H) {S : Set H} (hd : Dense S)
    (eqn : ∀ v ∈ S, ∀ w ∈ S,
       inner ℂ ((ContinuousLinearMap.adjoint a) v) (X w) = inner ℂ v (X (a w))) :
    ∀ w, a (X w) = X (a w) := by
  have onS : Set.EqOn (fun w => a (X w)) (fun w => X (a w)) S := by
    intro w hw
    apply ext_inner_left ℂ
    have ht : (fun v => inner ℂ v (a (X w))) = (fun v => inner ℂ v (X (a w))) := by
      refine Continuous.ext_on hd (continuous_id.inner continuous_const)
        (continuous_id.inner continuous_const) ?_
      intro v hv
      exact (ContinuousLinearMap.adjoint_inner_left a (X w) v).symm.trans (eqn v hv w hw)
    exact fun v => congrFun ht v
  exact fun w => congrFun (Continuous.ext_on hd (a.continuous.comp X.continuous)
    (X.continuous.comp a.continuous) onS) w

end LocalVI.Blocks
