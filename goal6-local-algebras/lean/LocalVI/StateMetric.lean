import Mathlib.Topology.MetricSpace.HausdorffDistance
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Tactic.Linarith

/-! The state metric is valid on arbitrary closed subsets of a unit ball
containing its center. Along every chain the metric is one real increment.
All infinite sums below use a fixed strictly positive probability list. -/
noncomputable section
namespace LocalVI.StateMetric
open Metric
variable {H : Type*} [MetricSpace H] {o : H}

structure Body (o : H) where
  points : Set H
  closed : IsClosed points
  center : o ∈ points
  bound : ∀ y ∈ points, dist y o ≤ 1

structure Probe (H : Type*) [MetricSpace H] where
  vec : ℕ → H
  dense : DenseRange vec
  weight : ℕ → ℝ
  pos : ∀ i, 0 < weight i
  total : HasSum weight 1

def gain (S : Body o) (x : H) := dist x o - infDist x S.points

theorem gain_unit (S : Body o) (x : H) :
    0 ≤ gain S x ∧ gain S x ≤ 1 := by
  unfold gain
  refine ⟨sub_nonneg.mpr (infDist_le_dist_of_mem S.center), ?_⟩
  by_contra! bad
  obtain ⟨y, hy, hd⟩ := (infDist_lt_iff (x := x) (r := dist x o - 1)
    (show S.points.Nonempty from ⟨o, S.center⟩)).mp (by linarith)
  linarith [dist_triangle x y o, S.bound y hy]

theorem gain_mono {S T : Body o} (h : S.points ⊆ T.points) (x : H) :
    gain S x ≤ gain T x := by
  exact sub_le_sub_left (infDist_le_infDist_of_subset h ⟨o,S.center⟩) _

theorem gain_separates (p : Probe H) {S T : Body o}
    (h : ∀ i, gain S (p.vec i) = gain T (p.vec i)) : S = T := by
  have eq := p.dense.equalizer (continuous_infDist_pt S.points)
    (continuous_infDist_pt T.points) (by
      funext i
      exact sub_right_inj.mp (h i))
  have pts : S.points = T.points := by
    ext x
    rw [S.closed.mem_iff_infDist_zero ⟨o,S.center⟩, T.closed.mem_iff_infDist_zero ⟨o,T.center⟩,
        show infDist x S.points = infDist x T.points from congrFun eq x]
  cases S
  cases T
  congr

def step (p : Probe H) (S T : Body o) (i : ℕ) :=
  p.weight i * |gain S (p.vec i) - gain T (p.vec i)|

def rho (p : Probe H) (S T : Body o) := ∑' i, step p S T i
def height (p : Probe H) (S : Body o) := ∑' i, p.weight i * gain S (p.vec i)

theorem step_unit (p : Probe H) (S T : Body o) (i : ℕ) :
    0 ≤ step p S T i ∧ step p S T i ≤ p.weight i := by
  unfold step
  refine ⟨mul_nonneg (p.pos i).le (abs_nonneg _), ?_⟩
  have s := gain_unit S (p.vec i)
  have t := gain_unit T (p.vec i)
  exact mul_le_of_le_one_right (p.pos i).le (abs_sub_le_iff.mpr ⟨by linarith, by linarith⟩)

theorem step_summable (p : Probe H) (S T : Body o) : Summable (step p S T) :=
  Summable.of_nonneg_of_le (fun i => (step_unit p S T i).1)
    (fun i => (step_unit p S T i).2) p.total.summable

theorem rho_unit (p : Probe H) (S T : Body o) :
    0 ≤ rho p S T ∧ rho p S T ≤ 1 := by
  refine ⟨tsum_nonneg (fun i => (step_unit p S T i).1), ?_⟩
  exact ((step_summable p S T).tsum_le_tsum
    (fun i => (step_unit p S T i).2) p.total.summable).trans_eq p.total.tsum_eq

theorem rho_zero (p : Probe H) (S T : Body o) : rho p S T = 0 ↔ S = T := by
  constructor
  · intro h
    apply gain_separates p
    intro i
    by_contra bad
    have pos : 0 < step p S T i := mul_pos (p.pos i)
      (abs_pos.mpr (sub_ne_zero.mpr bad))
    exact ((step_summable p S T).tsum_pos (fun j => (step_unit p S T j).1) i pos).ne' h
  · rintro rfl
    simp [rho, step]

theorem rho_symm (p : Probe H) (S T : Body o) : rho p S T = rho p T S := by
  apply tsum_congr
  intro i
  unfold step
  rw [abs_sub_comm]

theorem rho_triangle (p : Probe H) (S T U : Body o) :
    rho p S U ≤ rho p S T + rho p T U := by
  have a := step_summable p S T
  have b := step_summable p T U
  unfold rho
  rw [← a.tsum_add b]
  apply Summable.tsum_le_tsum _ (step_summable p S U) (a.add b)
  intro i
  unfold step
  rw [← mul_add]
  exact mul_le_mul_of_nonneg_left (abs_sub_le _ _ _) (p.pos i).le

theorem height_summable (p : Probe H) (S : Body o) :
    Summable (fun i => p.weight i * gain S (p.vec i)) :=
  Summable.of_nonneg_of_le (fun i => mul_nonneg (p.pos i).le (gain_unit S _).1)
    (fun i => mul_le_of_le_one_right (p.pos i).le (gain_unit S _).2) p.total.summable

theorem height_unit (p : Probe H) (S : Body o) :
    0 ≤ height p S ∧ height p S ≤ 1 := by
  refine ⟨tsum_nonneg (fun i => mul_nonneg (p.pos i).le (gain_unit S _).1), ?_⟩
  exact ((height_summable p S).tsum_le_tsum (fun i =>
    mul_le_of_le_one_right (p.pos i).le (gain_unit S _).2)
    p.total.summable).trans_eq p.total.tsum_eq

theorem radius_increment (p : Probe H) (S T : Body o) (h : S.points ⊆ T.points) :
    rho p S T = height p T - height p S := by
  unfold height
  rw [← (height_summable p T).tsum_sub (height_summable p S)]
  apply tsum_congr
  intro i
  unfold step
  rw [abs_sub_comm, abs_of_nonneg (sub_nonneg.mpr (gain_mono h _)), mul_sub]

theorem box_diameter (p : Probe H) {S T U V : Body o} {ε : ℝ}
    (h₁ : rho p S T ≤ ε) (h₂ : T.points ⊆ U.points)
    (h₃ : height p U - height p T ≤ ε) (h₄ : rho p U V ≤ ε) :
    rho p S V ≤ 3*ε := by
  linarith [rho_triangle p S T V, rho_triangle p T U V, radius_increment p T U h₂]

theorem integer_readout {h : ℝ} {d : ℕ} (hd : 0 < d)
    (lo : 2*(d:ℝ)-1 ≤ h) (hi : h ≤ 2*(d:ℝ)) : ⌈h/2⌉₊ = d := by
  rw [Nat.ceil_eq_iff hd.ne', Nat.cast_sub hd, Nat.cast_one]
  constructor <;> linarith

end LocalVI.StateMetric
