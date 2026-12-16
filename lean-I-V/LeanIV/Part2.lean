module
public import Mathlib.Analysis.ODE.Gronwall
public import Mathlib.Analysis.Matrix.PosDef
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum
public import Mathlib.Analysis.Calculus.Deriv.Prod
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.IteratedDeriv.Defs
public import Mathlib.Tactic.NoncommRing

public import Mathlib.Analysis.CStarAlgebra.Basic

public section
set_option autoImplicit false

/-! Ordered exchanges, scalar defects and analytic propagation. -/
namespace LeanIV.Part2
open scoped ComplexOrder
open Matrix ComplexConjugate

/-- L on all three adjacent pairs of two-letter blocks, including mixed sides. -/
theorem exchanges {A R : Type*} (W : A → A → A → A → A → A → R)
    (L₁ : ∀ a b c d e f, W a b c d e f = W c d a b e f)
    (L₂ : ∀ a b c d e f, W a b c d e f = W a d e b c f)
    (L₃ : ∀ a b c d e f, W a b c d e f = W a b e f c d)
    (X Y d D a b : A) :
    W X Y d D a b = W d D X Y a b ∧
    W d X Y a b D = W d D Y X b a ∧
    W X Y d a b D = W d D X a b Y := by
  exact ⟨L₁ .., (L₃ ..).trans (L₂ ..), (L₁ ..).trans ((L₃ ..).trans (L₂ ..))⟩

noncomputable def gram (q r : ℝ) (w : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(q:ℂ), w; conj w, (r:ℂ)]

theorem gramFacts {q r : ℝ} {w : ℂ} (h : (gram q r w).PosSemidef) :
    0 ≤ q ∧ 0 ≤ r ∧ w.re^2 + w.im^2 ≤ q*r := by
  have hq := (Complex.le_def.mp (h.diag_nonneg (i := 0))).1
  have hr := (Complex.le_def.mp (h.diag_nonneg (i := 1))).1
  have hw := h.det_nonneg
  simp only [det_fin_two,gram] at hw
  have hw' := (Complex.le_def.mp hw).1
  simp at hw'
  refine ⟨by simpa [gram] using hq, by simpa [gram] using hr, ?_⟩
  nlinarith

theorem sixForcesEquality {q r : ℝ} {w : ℂ} (h : (gram q r w).PosSemidef)
    (diag : r ≤ q) (cross : q ≤ w.re) :
    q = r ∧ w = (q:ℂ) ∧ q + r - 2*w.re = 0 := by
  obtain ⟨hq,hr,hw⟩ := gramFacts h
  have hi : w.im = 0 := by
    nlinarith [mul_le_mul_of_nonneg_left diag hq, pow_le_pow_left₀ hq cross 2]
  have he : w.re = q := by nlinarith [mul_le_mul_of_nonneg_left diag hq]
  have he' : q = r := by nlinarith [sq_nonneg (q-r)]
  exact ⟨he',Complex.ext he hi,by linarith⟩

theorem defectNonneg {q r : ℝ} {w : ℂ} (h : (gram q r w).PosSemidef) :
    0 ≤ q+r-2*w.re := by
  obtain ⟨hq,hr,hw⟩ := gramFacts h
  nlinarith [sq_nonneg (q-r),sq_nonneg w.im]

theorem reversedPair {A : Type*} (T : A → A) (W : A → A → A → A → ℝ)
    (a b : A) : (fun i j => W (T j) (T i) i j) b a = W (T a) (T b) b a := rfl

theorem weightedDefect {I : Type*} [Fintype I] (rev : I ≃ I)
    (q wt : I → ℝ) (w : I → ℂ) (hwt : ∀ i, 0 ≤ wt i)
    (symm : ∀ i, wt (rev i) = wt i)
    (psd : ∀ i, (gram (q i) (q (rev i)) (w i)).PosSemidef) :
    (∑ i, wt i * (q i - (w i).re)) =
      (∑ i, wt i * (q i + q (rev i) - 2*(w i).re))/2 ∧
    0 ≤ ∑ i, wt i * (q i - (w i).re) := by
  have hs : (∑ i, wt i * q (rev i)) = ∑ i, wt i * q i :=
    Fintype.sum_equiv rev _ _ (fun i => by rw [symm])
  have he : (∑ i, wt i * (q i - (w i).re)) =
      (∑ i, wt i * (q i + q (rev i) - 2*(w i).re))/2 := by
    simp only [mul_sub, mul_add, Finset.sum_sub_distrib, Finset.sum_add_distrib,hs,
      mul_left_comm (wt _) (2:ℝ), ← Finset.mul_sum]
    ring
  refine ⟨he,he.symm ▸ ?_⟩
  exact div_nonneg (Finset.sum_nonneg fun i _ => mul_nonneg (hwt i) (defectNonneg (psd i))) (by norm_num)

theorem twoOrders {q r : ℝ} {w v : ℂ}
    (h : (gram q r w).PosSemidef) (k : (gram r q v).PosSemidef)
    (hw : q ≤ w.re) (hv : r ≤ v.re) :
    q = r ∧ w = (q:ℂ) ∧ q+r-2*w.re = 0 := by
  apply sixForcesEquality h _ hw
  obtain ⟨hr,_,hdet⟩ := gramFacts k
  by_contra! hlt
  nlinarith [mul_lt_mul_of_pos_left hlt (lt_of_le_of_lt (gramFacts h).1 hlt),
    pow_le_pow_left₀ hr hv 2]

theorem seriesDefect {I : Type*} (rev : I ≃ I) (q wt : I → ℝ) (w : I → ℂ)
    (hwt : ∀ i, 0 < wt i) (symm : ∀ i, wt (rev i) = wt i)
    (psd : ∀ i, (gram (q i) (q (rev i)) (w i)).PosSemidef)
    (sq : Summable (fun i => wt i*q i)) (sw : Summable (fun i => wt i*(w i).re)) :
    let d := ∑' i, wt i*(q i - (w i).re)
    let D := fun i => q i + q (rev i) - 2*(w i).re
    2*d = ∑' i, wt i*D i ∧ 0 ≤ d ∧ (d ≤ 0 ↔ ∀ i, D i = 0) := by
  intro d D
  let F := fun i => wt i * D i
  have eq : F = fun i => wt i*q i + wt (rev i)*q (rev i) - 2*(wt i*(w i).re) := by
    funext i
    unfold F D
    rw [symm]
    ring
  have srev : Summable (fun i => wt (rev i)*q (rev i)) := rev.summable_iff.mpr sq
  have sum : Summable F := by rw [eq]; exact (sq.add srev).sub (sw.mul_left 2)
  have e : 2*d = ∑' i, F i := by
    unfold d
    simp only [mul_sub (wt _) (q _) _, eq]
    rw [sq.tsum_sub sw, (sq.add srev).tsum_sub (sw.mul_left 2),
      sq.tsum_add srev, sw.tsum_mul_left 2, rev.tsum_eq (fun i => wt i * q i)]
    ring
  have pos : ∀ i, 0 ≤ F i := fun i => mul_nonneg (hwt i).le (defectNonneg (psd i))
  refine ⟨e, by linarith [show 0 ≤ ∑' i, F i from tsum_nonneg pos], ?_⟩
  constructor
  · intro h i
    have u := sum.le_tsum i (fun j _ => pos j)
    have z : F i = 0 := le_antisymm (by linarith) (pos i)
    exact (mul_eq_zero.mp z).resolve_left (hwt i).ne'
  · intro h
    have z : (∑' i, F i) = 0 := by simp [F,h]
    linarith

section Signs
variable {R : Type*} [Ring R]

theorem reflectionSquare (A : R) (h : A*A = 1) : (-A)^2 = 1 := by rw [sq, neg_mul_neg,h]

theorem orthogonalPower (a b : R) (k : ℕ) (ha : a*a = 1) (hb : b*b = 1)
    (exchange : b*a = (-1:R)^k*(a*b)) : (a*b)^2 = (-1:R)^k := by
  calc
    _ = a*(b*a)*b := by simp only [sq,mul_assoc]
    _ = a*((-1:R)^k*(a*b))*b := by rw [exchange]
    _ = (-1:R)^k := by
      rw [← mul_assoc a, ((Commute.neg_one_left a).pow_left k).eq.symm,
        mul_assoc _ a, ← mul_assoc a a,ha,one_mul,mul_assoc,hb,mul_one]
theorem cliffordPair (a b : R) (ha : a*a = 1) (hb : b*b = 1)
    (orth : a*b + b*a = 0) : (-a)^2 = 1 ∧ (-b)^2 = 1 ∧ ((-a)*(-b))^2 = -1 := by
  refine ⟨reflectionSquare a ha, reflectionSquare b hb, ?_⟩
  rw [neg_mul_neg]
  simpa using orthogonalPower a b 1 ha hb
    (by simpa using (eq_neg_of_add_eq_zero_left (add_comm (b*a) (a*b) ▸ orth) : b*a = -(a*b)))
end Signs

noncomputable def green (s : ℝ) := 1/(9*(3+s)^2) - 1/(4*(4+s)^2)
noncomputable def kernelJet (a : ℝ) (j : ℕ) (s : ℝ) :=
  (-1:ℝ)^j * (Nat.factorial (j+1) : ℝ) / (a+s)^(j+2)
noncomputable def greenJet (j : ℕ) (s : ℝ) :=
  kernelJet 3 j s / 9 - kernelJet 4 j s / 4
noncomputable def majorant (j : ℕ) :=
  (1/81+1/64:ℝ)*(Nat.factorial (j+1):ℝ)/3^j

theorem greenPairing (s : ℝ) :
    (1+(1/(1-(-2-s))^2)*(1/(2-(-1:ℝ))^2)) -
      (1+(1/(-1-1:ℝ)^2)*(1/(2-(-2-s))^2)) = green s := by
  rw [show (1:ℝ)-(-2-s) = 3+s by ring,show (2:ℝ)-(-2-s) = 4+s by ring]
  unfold green
  norm_num [div_eq_mul_inv,mul_inv]
  ring

theorem greenInitial : green 0 = -17/5184 ∧ green 0 ≠ 0 := by norm_num [green]

theorem kernelJetStep (a s : ℝ) (j : ℕ) (ha : 0 < a+s) :
    HasDerivAt (kernelJet a j) (kernelJet a (j+1) s) s := by
  have hd := (hasDerivAt_const s ((-1:ℝ)^j*(Nat.factorial (j+1):ℝ))).div
    (((hasDerivAt_id' s).const_add a).pow (j+2)) (pow_ne_zero _ ha.ne')
  convert hd using 1
  · rfl
  unfold kernelJet
  rw [Nat.factorial_succ (j+1), Nat.cast_mul, pow_succ (-1:ℝ), show j+1+2 = (j+2)+1 by omega,
    pow_succ (a+s) (j+2), show j+2-1 = j+1 by omega]
  simp only [Pi.pow_apply,pow_succ (a+s)]
  push_cast
  field_simp
  ring

theorem greenDerivatives (j : ℕ) (s : ℝ) (hs : 0 ≤ s) :
    iteratedDeriv j green s = greenJet j s := by
  suffices h : ∀ n : ℕ, ∀ t : ℝ, -3 < t → iteratedDeriv n green t = greenJet n t by
    exact h _ _ (by linarith)
  intro n
  induction n with
  | zero =>
    intro t _
    simp [green,greenJet,kernelJet,div_eq_mul_inv]
  | succ n ih =>
    intro t ht
    have hd := ((kernelJetStep 3 t n (by linarith)).div_const 9).sub
      ((kernelJetStep 4 t n (by linarith)).div_const 4)
    rw [iteratedDeriv_succ]
    have he : iteratedDeriv n green =ᶠ[nhds t] greenJet n :=
      (lt_mem_nhds ht).mono fun x hx => ih x hx
    exact (hd.congr_of_eventuallyEq he).deriv

theorem greenBound (j : ℕ) (s : ℝ) (hs : 0 ≤ s) :
    |iteratedDeriv j green s| ≤ majorant j := by
  have aux (a : ℝ) (ha : 3 ≤ a) :
      |kernelJet a j s| ≤ (Nat.factorial (j+1) : ℝ)/(3^j*a^2) := by
    have ha' : 0 < a := by linarith
    simp only [kernelJet, abs_div,abs_mul,abs_pow,abs_neg,abs_one,one_pow,one_mul,
      Nat.abs_cast,abs_of_pos (add_pos_of_pos_of_nonneg ha' hs)]
    rw [pow_add]
    exact div_le_div_of_nonneg_left (by positivity) (by positivity)
      (mul_le_mul (pow_le_pow_left₀ (by norm_num) (by linarith) _)
        (pow_le_pow_left₀ ha'.le (by linarith) _) (by positivity) (by positivity))
  rw [greenDerivatives j s hs,greenJet]
  refine (abs_sub _ _).trans ?_
  rw [abs_div,abs_div,abs_of_pos (by norm_num : (0:ℝ)<9),abs_of_pos (by norm_num : (0:ℝ)<4)]
  refine (add_le_add (div_le_div_of_nonneg_right (aux 3 le_rfl) (by norm_num : (0:ℝ) ≤ 9))
    (div_le_div_of_nonneg_right (aux 4 (by norm_num)) (by norm_num : (0:ℝ) ≤ 4))).trans ?_
  unfold majorant
  field_simp
  linarith

theorem ratio (j : ℕ) : majorant (j+1) / majorant j = ((j:ℝ)+2)/3 := by
  unfold majorant
  rw [Nat.factorial_succ (j+1),Nat.cast_mul,pow_succ]
  have hj : (0:ℝ) < (Nat.factorial (j+1) : ℝ) := by positivity
  push_cast
  field_simp
  ring
end LeanIV.Part2
end

public section
namespace LeanIV.Part2
open Set

/-- A finite jet in the sup norm. The last slot is the constant derivative cap. -/
noncomputable def jet (q : ℕ) (D : ℕ → ℝ → ℂ) (M : ℕ → ℝ) (r x : ℝ)
    (i : Fin (q+1)) : ℂ :=
  if i.val < q then (r^i.val*M i.val)⁻¹ • D i.val x else ((r^q)⁻¹ : ℝ) • (1:ℂ)

theorem jetDominates (q : ℕ) (D : ℕ → ℝ → ℂ) (M : ℕ → ℝ)
    {r x : ℝ} (hr : 0 < r) (hM : ∀ j, 0 < M j)
    (bound : ‖D q x‖ ≤ M q) (j : ℕ) (hj : j ≤ q) :
    ‖D j x‖ / (r^j*M j) ≤ ‖jet q D M r x‖ := by
  have hMj := hM j
  have h := norm_le_pi_norm (jet q D M r x) ⟨j,by omega⟩
  refine le_trans ?_ h
  simp only [jet]
  split_ifs with h'
  · rw [norm_smul, Real.norm_of_nonneg (by positivity),div_eq_mul_inv,mul_comm]
  · have he : j = q := by omega
    subst j
    rw [norm_smul, norm_one, mul_one,Real.norm_of_nonneg (by positivity),div_le_iff₀ (by positivity)]
    rwa [← mul_assoc, inv_mul_cancel₀ (by positivity),one_mul]

/-- Non-strict Bang estimate proved via Gronwall on the finite derivative jet.
The radius base r may be chosen as exp(1). No infinite-order premise is needed here. -/
theorem bangFinite (q : ℕ) (D : ℕ → ℝ → ℂ) (M : ℕ → ℝ) {r μ x h B : ℝ}
    (hr : 0 < r) (hμ : 0 ≤ μ) (hM : ∀ i, 0 < M i)
    (ratio : ∀ i, i < q → M (i+1) ≤ μ*M i)
    (tower : ∀ i, i < q → ∀ t ∈ Icc (0:ℝ) 1,
      HasDerivAt (D i) (D (i+1) (x+h*t)) (x+h*t))
    (bound : ∀ t ∈ Icc (0:ℝ) 1, ‖D q (x+h*t)‖ ≤ M q)
    (initial : ∀ i, i < q → ‖D i x‖ / (r^i*M i) ≤ B) :
    ∀ j, j ≤ q → ‖D j (x+h)‖ / (r^j*M j) ≤ max B (r^q)⁻¹ * Real.exp (r*μ*|h|) := by
  let F := fun t : ℝ => jet q D M r (x+h*t)
  let F' := fun (t : ℝ) (i : Fin (q+1)) =>
    if i.val < q then (r^i.val*M i.val)⁻¹ • (h • D (i.val+1) (x+h*t)) else 0
  have derivs : ∀ t ∈ Icc (0:ℝ) 1, HasDerivAt F (F' t) t := by
    intro t ht
    apply hasDerivAt_pi.mpr
    intro i
    by_cases hi : i.val < q
    · simp only [F,F',jet,ite_eq_left hi]
      have dh : HasDerivAt (fun u => x+h*u) h t := by
        simpa using ((hasDerivAt_id' t).const_mul h).const_add x
      exact ((tower _ hi t ht).scomp t dh).const_smul ((r^i.val*M i.val)⁻¹ : ℝ)
    · simp only [F,F',jet,ite_eq_right hi]
      exact hasDerivAt_const _ _
  have start : ‖F 0‖ ≤ max B (r^q)⁻¹ := by
    apply (pi_norm_le_iff_of_nonneg (le_max_of_le_right (by positivity))).mpr
    intro i
    have hMi := hM i.val
    simp only [F,jet,mul_zero,add_zero]
    split_ifs with hi
    · rw [norm_smul,Real.norm_of_nonneg (by positivity),mul_comm,← div_eq_mul_inv]
      exact (initial _ hi).trans (le_max_left _ _)
    · rw [norm_smul,norm_one,mul_one,Real.norm_of_nonneg (by positivity)]
      exact le_max_right _ _
  have speed : ∀ t ∈ Ico (0:ℝ) 1, ‖F' t‖ ≤ (r*μ*|h|)*‖F t‖ + 0 := by
    intro t ht
    rw [add_zero]
    apply (pi_norm_le_iff_of_nonneg (by positivity)).mpr
    intro i
    have hMi := hM i.val
    have hMn := hM (i.val+1)
    simp only [F']
    split_ifs with hi
    · rw [norm_smul,norm_smul,Real.norm_of_nonneg (by positivity),Real.norm_eq_abs]
      have hc := jetDominates q D M hr hM (bound t (Ico_subset_Icc_self ht))
        (i.val+1) hi
      have h1 : ‖D (i.val+1) (x+h*t)‖ ≤ ‖F t‖*(r^(i.val+1)*M (i.val+1)) :=
        (div_le_iff₀ (by positivity)).mp hc
      rw [inv_mul_le_iff₀ (by positivity)]
      refine (mul_le_mul_of_nonneg_left h1 (abs_nonneg h)).trans ?_
      rw [pow_succ]
      calc
        _ ≤ |h| * (‖F t‖ * (r^i.val * r * (μ*M i.val))) := by
          gcongr
          exact ratio _ hi
        _ = _ := by ring
    · rw [norm_zero]; positivity
  have hfinal := norm_le_gronwallBound_of_norm_deriv_right_le
    (fun t ht => (derivs t ht).continuousAt.continuousWithinAt)
    (fun t ht => (derivs t (Ico_subset_Icc_self ht)).hasDerivWithinAt)
    start speed 1 (right_mem_Icc.mpr zero_le_one)
  rw [gronwallBound_ε0,sub_zero,mul_one] at hfinal
  intro j hj
  have hstep := (jetDominates q D M hr hM (bound 1 (right_mem_Icc.mpr zero_le_one)) j hj).trans hfinal
  simpa only [mul_one] using hstep

theorem bangSupremum (q : ℕ) (D : ℕ → ℝ → ℂ) (M : ℕ → ℝ) {μ x h B B' : ℝ}
    (hμ : 0 ≤ μ) (hM : ∀ i, 0 < M i) (ratio : ∀ i, i < q → M (i+1) ≤ μ*M i)
    (tower : ∀ i, i < q → ∀ t ∈ Icc (0:ℝ) 1,
      HasDerivAt (D i) (D (i+1) (x+h*t)) (x+h*t))
    (bound : ∀ i, ∀ t ∈ Icc (0:ℝ) 1, ‖D i (x+h*t)‖ ≤ M i)
    (initial : IsLUB (range fun i => ‖D i x‖ / (Real.exp 1 ^ i*M i)) B)
    (final : IsLUB (range fun i => ‖D i (x+h)‖ / (Real.exp 1 ^ i*M i)) B') :
    B' ≤ max B (Real.exp (-(q:ℝ))) * Real.exp (Real.exp 1*μ*|h|) := by
  have e := Real.exp_pos 1
  have he : 1 ≤ Real.exp 1 := Real.one_le_exp_iff.mpr zero_le_one
  rw [Real.exp_neg, show Real.exp (q:ℝ) = Real.exp 1 ^ q by simp]
  apply final.2
  rintro _ ⟨j,rfl⟩
  by_cases hj : j ≤ q
  · exact bangFinite q D M e hμ hM ratio tower (bound q)
      (fun i _ => initial.1 (mem_range_self i)) j hj
  have hMj := hM j
  have hjq := pow_le_pow_right₀ he (le_of_not_ge hj)
  have hb := bound j 1 (right_mem_Icc.mpr zero_le_one)
  rw [mul_one] at hb
  calc
    _ ≤ (Real.exp 1 ^ j)⁻¹ := by
      rw [div_le_iff₀ (by positivity), ← mul_assoc, inv_mul_cancel₀ (by positivity),one_mul]
      exact hb
    _ ≤ (Real.exp 1 ^ q)⁻¹ := inv_anti₀ (by positivity) hjq
    _ ≤ max B (Real.exp 1 ^ q)⁻¹ := le_max_right _ _
    _ ≤ _ := le_mul_of_one_le_right (le_max_of_le_right (by positivity))
      (Real.one_le_exp_iff.mpr (by positivity))

section Compression
variable {A : Type*} [NormedRing A] [StarRing A] [NormedStarGroup A]

theorem replaceContraction {a b z : A} (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) (hz : ‖z‖ ≤ 1) :
    ‖a*z*star a - b*z*star b‖ ≤ 2*‖a-b‖ := by
  rw [show a*z*star a-b*z*star b = (a-b)*z*star a + b*z*star (a-b) by
    rw [star_sub]; noncomm_ring]
  refine (norm_add_le _ _).trans ?_
  have aux (x y u : A) : ‖x*y*star u‖ ≤ ‖x‖*‖y‖*‖u‖ := by
    apply (norm_mul_le _ _).trans
    rw [norm_star]
    exact mul_le_mul_of_nonneg_right (norm_mul_le x y) (norm_nonneg u)
  refine (add_le_add (aux _ _ _) (aux _ _ _)).trans ?_
  calc
    _ ≤ ‖a-b‖*1*1 + 1*1*‖a-b‖ := by gcongr
    _ = _ := by ring

theorem stinespringError {L P W Y a z y u v : A} {ε δ : ℝ}
    (hl : ‖L‖ ≤ 1) (hp : ‖P‖ ≤ 1) (hw : ‖W‖ ≤ 1) (hy : ‖Y‖ ≤ 1)
    (ha : ‖a‖ ≤ 1) (hz : ‖z‖ ≤ 1)
    (corner : ‖L-P‖^2 ≤ 2*δ) (frame : ‖W-Y‖ ≤ δ)
    (identity : P*a*star P = W*z*star W)
    (first : ‖u-L*a*star L‖ ≤ ε) (second : ‖z-y‖ ≤ ε)
    (target : v = Y*y*star Y) :
    ‖u-v‖ ≤ 2*ε + 2*δ + 2*Real.sqrt (2*δ) := by
  have h1 := replaceContraction hl hp ha
  rw [identity] at h1
  have h2 := replaceContraction hw hy hz
  have h3 : ‖Y*z*star Y-Y*y*star Y‖ ≤ ε := by
    rw [← sub_mul, ← mul_sub]
    refine (norm_mul_le _ _).trans ?_
    rw [norm_star]
    refine (mul_le_mul_of_nonneg_right (norm_mul_le _ _) (norm_nonneg _)).trans ?_
    calc
      _ ≤ 1*‖z-y‖*1 := by gcongr
      _ ≤ _ := by simpa
  rw [target]
  have tri (x y z : A) : ‖x-z‖ ≤ ‖x-y‖+‖y-z‖ := by
    simpa only [dist_eq_norm] using dist_triangle x y z
  have h4 := tri u (L*a*star L) (Y*y*star Y)
  have h5 := tri (L*a*star L) (W*z*star W) (Y*y*star Y)
  have h6 := tri (W*z*star W) (Y*z*star Y) (Y*y*star Y)
  linarith [Real.le_sqrt_of_sq_le corner]
/-- Padded row convention. Here L denotes the adjoint of the column
called L in II.3, and V is the amplified isometry. -/
theorem cornerEstimate [CStarRing A] [NormOneClass A]
    {L V W Y : A} {δ : ℝ} (iso : L*star L = Y*star Y)
    (comp : L*V = W) (support : W*(star V*V) = W)
    (hw : ‖W‖ ≤ 1) (hy : ‖Y‖ ≤ 1) (hδ : ‖W-Y‖ ≤ δ) :
    ‖L-W*star V‖^2 ≤ 2*δ := by
  have e : (L-W*star V)*star (L-W*star V) = Y*star Y-W*star W := by
    rw [star_sub, star_mul, star_star, sub_mul, mul_sub, mul_sub, iso,
      ← mul_assoc L V, comp, mul_assoc W (star V) (star L),
      ← star_mul, comp, ← mul_assoc (W*star V) V, mul_assoc W (star V) V, support]
    noncomm_ring
  rw [sq, ← CStarRing.norm_self_mul_star, e, norm_sub_rev]
  have b := replaceContraction hw hy (z := 1) (by simp)
  simp only [mul_one] at b
  linarith
end Compression
end LeanIV.Part2
end
