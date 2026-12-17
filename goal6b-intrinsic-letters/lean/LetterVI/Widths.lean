import Mathlib.Topology.MetricSpace.Pseudo.Defs
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace LetterVI.Widths

/-! Reconstruction of temporal midpoints, radii, and distances from comparisons. -/
noncomputable section

def w (ri rk dik : ℝ) := rk-ri-dik

theorem ball_order (s ti tj ri rj d : ℝ) :
    |s+ti-tj|+d+ri < rj ↔
      (tj-ti)-w ri rj d < s ∧ s < (tj-ti)+w ri rj d := by
  unfold w
  rw [show |s+ti-tj|+d+ri < rj ↔ |s+ti-tj| < rj-ri-d by
    constructor <;> intro h <;> linarith, abs_lt]
  constructor <;> rintro ⟨a,b⟩ <;> constructor <;> linarith

theorem midpoint (ti tj a : ℝ) :
    ((tj-ti-a)+(tj-ti+a))/2 = tj-ti := by ring

theorem offset (ti tj tk : ℝ) : (tk-tj)-(tk-ti) = ti-tj := by ring

theorem width_difference (ri rj rk dik djk : ℝ) :
    w ri rk dik - w rj rk djk = rj-ri + djk-dik := by unfold w; ring

theorem comparison_bounds {M : Type*} [PseudoMetricSpace M]
    (i j k : M) (ri rj rk : ℝ) :
    |(w ri rk (dist i k)-w rj rk (dist j k))-(rj-ri)| ≤ dist i j := by
  rw [width_difference, show rj-ri + dist j k-dist i k-(rj-ri) =
    dist j k - dist i k by ring, abs_le]
  constructor
  · linarith [dist_triangle i j k]
  · linarith [dist_triangle j i k, dist_comm j i]

theorem half_range (b d : ℝ) : ((b+d)-(b-d))/2 = d := by ring

theorem outer_approximation {M : Type*} [PseudoMetricSpace M]
    (i j k : M) (ri rj rk : ℝ) :
    rj-ri + dist i j - 2*dist i k ≤ w ri rk (dist i k)-w rj rk (dist j k) := by
  rw [width_difference]
  linarith [dist_triangle i k j, dist_comm j k]

theorem width_errors {a b c d ε : ℝ} (h₁ : |a-b| ≤ ε) (h₂ : |c-d| ≤ ε) :
    |(a-c)-(b-d)| ≤ 2*ε := by
  rw [abs_le] at *
  constructor <;> linarith

theorem spread_errors {s i u v d ε : ℝ} (h : |s-u| ≤ 2*ε)
    (h' : |i-v| ≤ 2*ε) (eq : (u-v)/2 = d) :
    |(s-i)/2 - d| ≤ 2*ε := by
  rw [abs_le] at h h' ⊢
  constructor <;> linarith

theorem square_distance_error {x y D ε : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hd : x ≤ D) (he : |x-y| ≤ 2*ε) : |x^2-y^2| ≤ 4*ε*(D+ε) := by
  have h₀ := abs_le.mp he
  have he' : 0 ≤ ε := by linarith [abs_nonneg (x-y)]
  rw [sq_sub_sq, abs_mul, abs_of_nonneg (add_nonneg hx hy), mul_comm (x+y)]
  calc
    _ ≤ 2*ε * (2*(D+ε)) :=
      mul_le_mul he (by linarith) (add_nonneg hx hy) (by linarith)
    _ = 4*ε*(D+ε) := by ring

theorem gram_error {a b c a' b' c' e : ℝ} (ha : |a-a'| ≤ 4*e)
    (hb : |b-b'| ≤ 4*e) (hc : |c-c'| ≤ 4*e) :
    |(a+b-c)/2 - (a'+b'-c')/2| ≤ 6*e := by
  rw [abs_le] at *
  constructor <;> linarith
end

end LetterVI.Widths
