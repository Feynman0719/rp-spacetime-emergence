import LocalVI.Heat
import Mathlib.Data.Nat.Choose.Basic

/-! Multiplicities in the two realizations of a time-axis system.
    All identities hold for arbitrary degrees, without truncating the tower. -/
namespace LocalVI.Axis
open Finset

/-- Number of harmonic homogeneous polynomials in k + 3 variables.
    It is the difference of the degree counts at l and l - 2. -/
theorem harmonic (l k : ℕ) :
    ((l+k+2).choose (k+2) - (l+k).choose (k+2)) * (k+1) =
      (2*l+k+1) * (l+k).choose k := by
  have grow : (l+k+2).choose (k+2) =
      (l+k+1).choose (k+1) + ((l+k).choose (k+1) + (l+k).choose (k+2)) := by
    rw [Nat.choose_succ_succ (l+k+1) (k+1), Nat.choose_succ_succ (l+k) (k+1)]
  rw [grow, ← Nat.add_assoc, Nat.add_sub_cancel, Nat.add_mul,
    ← Nat.add_one_mul_choose_eq, Nat.choose_succ_right_eq, Nat.add_sub_cancel]
  ring

theorem diagonal (l k : ℕ) :
    ∑ i ∈ range (l+1), (i+k).choose k = (l+k+1).choose (k+1) := by
  induction l with
  | zero => simp
  | succ l ih =>
    rw [sum_range_succ, ih, show l.succ+k=l+k+1 by omega,
      Nat.choose_succ_succ (l+k+1) k, Nat.add_comm]

/-- Match every lowest weight j+1 for j=l+a, a positive.
    The index i runs over helicity pairs of absolute helicity i+a. -/
theorem equal_counts (l a : ℕ) (ha : 0 < a) :
    2 * (2*a+1) * ((l+2*a+2).choose (2*a+2) - (l+2*a).choose (2*a+2)) =
      2 * (2*(l+a)+1) * ∑ i ∈ range (l+1), (i+(2*a-1)).choose (2*a-1) := by
  rw [diagonal, show (l+(2*a-1)+1)=l+2*a by omega, show 2*a-1+1=2*a by omega]
  have h := harmonic l (2*a)
  rw [Nat.mul_comm _ (2*a+1)] at h
  rw [Nat.mul_assoc, h]
  ring

/-- Sum the degree counts through l for the full rotation eigenspace. -/
theorem rotation (l k : ℕ) :
    (∑ i ∈ range (l+1), ((i+k+2).choose (k+2) - (i+k).choose (k+2))) =
      (l+k+2).choose (k+2) + (l+k+1).choose (k+2) := by
  induction l with
  | zero =>
    simp [Nat.choose_eq_zero_of_lt (show k<k+2 by omega)]
  | succ l ih =>
    have pos : (l+k+1).choose (k+2) ≤ (l+k+1+2).choose (k+2) :=
      Nat.choose_le_choose _ (by omega)
    rw [sum_range_succ, ih, show l.succ+k=l+k+1 by omega,
        show l+k+1+1=l+k+2 by omega]
    omega

/-- Spectral count at rotation energy n for the six-dimensional example. -/
theorem six_dimensions (n : ℕ) :
    2 * (∑ j ∈ range n, (2*(j:ℝ)+1)*j*(j+1)) = (n:ℝ)^4 - (n:ℝ)^2 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih]
    push_cast
    ring

end LocalVI.Axis
