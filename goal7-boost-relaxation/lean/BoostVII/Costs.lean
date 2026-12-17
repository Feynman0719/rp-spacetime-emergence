import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace BoostVII.Costs

theorem square_completion (p q r : ℝ) (hr : 0 < r) :
    (p-q)^2 - (p^2 * (1-1/r) - q^2 * (r-1)) = (p-q*r)^2 / r := by
  field_simp
  ring

theorem one_effect (p q r : ℝ) (hr : 0 < r) :
    p^2 * (1-1/r) - q^2 * (r-1) ≤ (p-q)^2 := by
  have h := square_completion p q r hr
  apply sub_nonneg.mp
  rw [h]
  exact div_nonneg (sq_nonneg _) hr.le

theorem tv_lower (v j d : ℝ) (h : v ≤ 2*d-d^2) (hv : 0 ≤ v) (he : j = d^2) :
    v^2 ≤ 4*j := by
  have hb : v ≤ 2*d := by nlinarith [sq_nonneg d]
  nlinarith [mul_nonneg (sub_nonneg.mpr hb) (show 0 ≤ 2*d+v by linarith)]

theorem markov_lower (v p q : ℝ) (h : v = p-q) :
    v^2/2 = ((p-(p+q)/2)^2+(q-(p+q)/2)^2) := by rw [h]; ring

theorem plateau (s t : ℝ) (h : s = ((1+t)^2-1)/4) :
    ((1+t)^2/4 + (3/4-s) = 1) ∧
    ((1+t)*t/4-t/4 = t^2/4) := by
  rw [h]
  constructor <;> ring

theorem half_value : (1/2 : ℝ)^2 / 4 = 1/16 := by ring

theorem gaussian_pair (a b c : ℝ) (ha : 0 ≤ a) (hb : b ≤ 0) (hc : a-b=c) :
    0 ≤ c := by linarith

theorem sum_effects {ι : Type*} (s : Finset ι) (p q r : ι → ℝ)
    (hr : ∀ i ∈ s, 0 < r i) (hp : ∑ i ∈ s, (p i)^2 = 1)
    (hq : ∑ i ∈ s, (q i)^2 = 1) :
    (∑ i ∈ s, ((p i)^2 * (1-1/r i) - (q i)^2 * (r i-1))) ≤
      2 - 2 * ∑ i ∈ s, p i * q i := by
  calc
    _ ≤ ∑ i ∈ s, (p i - q i)^2 :=
      Finset.sum_le_sum (fun i hi => one_effect (p i) (q i) (r i) (hr i hi))
    _ = ∑ i ∈ s, ((p i)^2 + (q i)^2 - 2 * (p i * q i)) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by
      rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, hp, hq]
      ring

theorem envelope (p q m : ℝ) (hp : 0 ≤ p) (h1 : p ≤ 1) (hm : 0 ≤ m)
    (hmq : m ≤ q) (hm1 : m ≤ 1) :
    max (p-q) 0 ^ 2 ≤ p^2 * (1-m)^2 := by
  have h : max (p-q) 0 ≤ p*(1-m) :=
    max_le (by nlinarith) (mul_nonneg hp (sub_nonneg.mpr hm1))
  rw [← mul_pow]
  exact pow_le_pow_left₀ (le_max_right _ _) h 2

end BoostVII.Costs
