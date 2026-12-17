import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Nat.Cast.Order.Ring
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Finite helicity multiplicities and the elementary lower estimates. -/
namespace LocalVI.Heat
open Finset

theorem spin_sum (n : ℕ) :
    ∑ j ∈ range n, (2*(j:ℝ)+1) = (n:ℝ)^2 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    push_cast
    ring

theorem helicity (n h : ℕ) (ht : h ≤ n) :
    ∑ j ∈ range (n-h), (2*((j:ℝ)+h)+1) = (n:ℝ)^2-(h:ℝ)^2 := by
  have gen (k : ℕ) :
      ∑ j ∈ range k, (2*((j:ℝ)+h)+1) = ((k:ℝ)+h)^2-(h:ℝ)^2 := by
    induction k with
    | zero => simp
    | succ k ih =>
      rw [sum_range_succ, ih]
      push_cast
      ring
  rw [gen, Nat.cast_sub ht, sub_add_cancel]

theorem maxwell (n : ℕ) (hn : 1 ≤ n) :
    2*(∑ j ∈ range (n-1), (2*((j:ℝ)+1)+1)) = 2*((n:ℝ)^2-1) := by
  simpa using congrArg (fun r : ℝ => 2*r) (helicity n 1 hn)

theorem squares (n : ℕ) :
    6*(∑ j ∈ range n, (j:ℝ)^2) = n*((n:ℝ)-1)*(2*n-1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih]
    push_cast
    ring

/-- The zero-helicity term occurs only once. -/
theorem tower (n : ℕ) :
    2*(∑ h ∈ range n, ((n:ℝ)^2-(h:ℝ)^2))-(n:ℝ)^2 =
      (4*(n:ℝ)^3-n)/3 := by
  rw [sum_sub_distrib, sum_const, card_range, nsmul_eq_mul]
  linarith only [squares n]

theorem tower_positive_bounds (n : ℕ) :
    (n:ℝ)^3 ≤ (4*(n:ℝ)^3-n)/3 ∧
      (4*(n:ℝ)^3-n)/3 ≤ 2*(n:ℝ)^3 := by
  rcases n with _ | n
  · norm_num
  push_cast
  constructor <;> nlinarith [show (0:ℝ) ≤ n by positivity,
    show (0:ℝ) ≤ (n:ℝ)^3 by positivity]

theorem energy_base {r heat : ℝ} (hr : 6/7 ≤ r) (ht : 39/64 ≤ heat) :
    2 < (1+r*heat)^2 := by
  have hh := mul_le_mul hr ht (by norm_num) (show 0 ≤ r by linarith)
  nlinarith

theorem boost_fraction {a t : ℝ} (ha : 0 ≤ a) (ht : 0 ≤ t) (hu : t ≤ 1) :
    t ≤ (a+t)/(1+a*t) := by
  rw [le_div_iff₀ (by positivity : (0:ℝ) < 1+a*t)]
  nlinarith [mul_nonneg ha (show 0 ≤ 1-t^2 by nlinarith)]

theorem negative_boost {k ρ c h time p v : ℝ}
    (hp : 0 < h) (hk : k ≤ ρ*h) (hz : time*p ≥ |time| * v*h)
    (hneg : c - |time| * v + ρ < 0) : k + c*h - time*p < 0 := by
  linarith only [hk, hz, mul_neg_of_neg_of_pos hneg hp]

end LocalVI.Heat
