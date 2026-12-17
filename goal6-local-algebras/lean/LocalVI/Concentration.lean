import LocalVI.Nuclear
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The low-frequency compression argument, finite spectral sums,
and the invariant coherent preparation for the order-three twist. -/
namespace LocalVI.Concentration
open Finset

theorem cutoff_loss {δ : ℝ} (hd : 0 ≤ δ) (hu : δ ≤ 1/8) :
    4*δ ≤ 1-1/(1+8*δ)^2 := by
  have hm : 0 ≤ 12 - 256*δ^2 := by nlinarith
  have hh : 1 ≤ (1-4*δ)*(1+8*δ)^2 := by nlinarith [mul_nonneg hd hm]
  have hdv := (div_le_iff₀ (by positivity : (0:ℝ) < (1+8*δ)^2)).mpr hh
  linarith

theorem singular_low {δ s a : ℝ} (hd : 0 < δ) (hu : δ ≤ 1/8)
    (hs : 1-δ ≤ s) (h : 4*δ*(1-a) ≤ 1-s^2) : 1/2 ≤ a := by
  have hh : (1-δ)^2 ≤ s^2 := pow_le_pow_left₀ (by linarith) hs 2
  apply le_of_mul_le_mul_left _ hd
  nlinarith

variable {ι κ : Type*}

theorem spectral_mass (I : Finset ι) (μ low loss : ι → ℝ)
    {δ s : ℝ} (hd : 0 < δ) (hu : δ ≤ 1/8) (hs : 1-δ ≤ s)
    (hp : ∀ i ∈ I, 0 ≤ μ i) (h1 : ∑ i ∈ I, μ i = 1)
    (h2 : ∑ i ∈ I, μ i * loss i = 1-s^2)
    (hl : ∀ i ∈ I, 4*δ*(1-low i) ≤ loss i) :
    1/2 ≤ ∑ i ∈ I, μ i * low i := by
  apply singular_low hd hu hs
  calc
    _ = 4*δ*((∑ i ∈ I, μ i) - ∑ i ∈ I, μ i * low i) := by rw [h1]
    _ = ∑ i ∈ I, μ i*(4*δ*(1-low i)) := by
      rw [← sum_sub_distrib, Finset.mul_sum]
      exact sum_congr rfl fun i _ => by ring
    _ ≤ ∑ i ∈ I, μ i * loss i := sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (hl i hi) (hp i hi)
    _ = _ := h2

/-- Count right singular vectors by the Hilbert-Schmidt budget of the low rows. -/
theorem concentration_count (J : Finset κ) (I : Finset ι)
    (μ : κ → ι → ℝ) (low row : ι → ℝ)
    (h : ∀ j ∈ J, 1/2 ≤ ∑ i ∈ I, μ j i * low i)
    (hrow : ∀ i ∈ I, (∑ j ∈ J, μ j i) ≤ row i)
    (hl : ∀ i ∈ I, 0 ≤ low i) :
    (J.card : ℝ) ≤ 2 * ∑ i ∈ I, row i * low i := by
  have h1 := sum_le_sum h
  rw [sum_const, nsmul_eq_mul, Finset.sum_comm] at h1
  have h2 : (∑ i ∈ I, ∑ j ∈ J, μ j i * low i) ≤ ∑ i ∈ I, row i * low i := by
    apply sum_le_sum
    intro i hi
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (hrow i hi) (hl i hi)
  linarith only [h1,h2]

theorem coherent_margin {μ r : ℝ} (h : 0 ≤ μ) (hu : μ ≤ 1/50) (hr : 0 ≤ r)
    (he : r^2*(1+μ)^2 = (1+2*μ^3)/3-μ^2) : 1/2 < r := by
  by_contra! hle
  have h1 : r^2 ≤ (1/2:ℝ)^2 := pow_le_pow_left₀ hr hle 2
  have h2 := mul_le_mul_of_nonneg_right h1 (sq_nonneg (1+μ))
  nlinarith [show 0 ≤ μ^3 by positivity]

theorem coherent_energy {r t : ℝ} (hr : 1/2 < r) (ht : 9/10 ≤ t) :
    2 < (1 + r*t)^2 := by
  have hm := mul_le_mul hr.le ht (by norm_num) (by linarith)
  nlinarith

end LocalVI.Concentration
