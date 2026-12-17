import LetterVI.Reference
import LetterVI.Transfer
import Mathlib.Topology.Instances.AddCircle.DenseSubgroup
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp

namespace LetterVI.ClockTest

/-! Internal time and perturbations after spectral reduction. -/
open scoped InnerProductSpace
open Real
noncomputable section

def discrepancy (r : ℝ) : ℝ := ‖Complex.exp ((r : ℂ) * (2 * π * Complex.I)) - 1‖

theorem periodic_offset (r : ℝ) (n : ℤ) :
    discrepancy (r + n) = discrepancy r := by
  simp only [discrepancy, Complex.ofReal_add, Complex.ofReal_intCast, add_mul,
    Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]

theorem antipode : discrepancy (1/2) = 2 := by
  have e : (((1/2 : ℝ) : ℂ) * (2 * π * Complex.I)) = π * Complex.I := by
    push_cast
    ring
  unfold discrepancy
  rw [e, Complex.exp_pi_mul_I, show -1 - 1 = (-2 : ℂ) by norm_num]
  simp

theorem irrational_cost (x d : ℝ) (irr : Irrational x)
    (ub : ∀ n : ℤ, discrepancy (n*x) ≤ d) : 2 ≤ d := by
  have dense : Dense (AddSubgroup.closure {x, (1 : ℝ)} : Set ℝ) :=
    dense_addSubgroupClosure_pair_iff.mpr (by simpa)
  have closed : IsClosed {r | discrepancy r ≤ d} :=
    isClosed_le (by unfold discrepancy; fun_prop) continuous_const
  have sub : (AddSubgroup.closure {x, (1 : ℝ)} : Set ℝ) ⊆ {r | discrepancy r ≤ d} := by
    intro r hr
    obtain ⟨n,m,rfl⟩ := AddSubgroup.mem_closure_pair.mp hr
    change discrepancy _ ≤ d
    rw [zsmul_eq_mul,zsmul_eq_mul,mul_one,periodic_offset]
    exact ub n
  have h : discrepancy (1/2) ≤ d := closure_minimal sub closed (dense (1/2))
  rwa [antipode] at h

theorem ratio_choice (s t z : ℝ) (hz : z ≠ 0) (irr : Irrational (s/t)) :
    Irrational (s*z/π) ∨ Irrational (t*z/π) := by
  by_contra! h
  have a : s*z/π ∈ Set.range ((↑) : ℚ → ℝ) := not_not.mp h.1
  have b : t*z/π ∈ Set.range ((↑) : ℚ → ℝ) := not_not.mp h.2
  obtain ⟨m,hm⟩ := a
  obtain ⟨n,hn⟩ := b
  apply irr.ne_rat (m/n)
  rw [Rat.cast_div, hm, hn, div_div_div_cancel_right₀ Real.pi_ne_zero, mul_div_mul_right s t hz]

theorem two_readings (s t z u v : ℝ) (hz : z ≠ 0) (irr : Irrational (s/t))
    (a : ∀ n : ℤ, discrepancy (s*(n*z)/π) ≤ u)
    (b : ∀ n : ℤ, discrepancy (t*(n*z)/π) ≤ v)
    (hu : u ≤ 2) (hv : v ≤ 2) : max u v = 2 := by
  refine le_antisymm (max_le hu hv) ?_
  rcases ratio_choice s t z hz irr with hs | ht
  · apply le_max_of_le_left
    apply irrational_cost _ _ hs
    intro n
    rw [show (n : ℝ)*(s*z/π) = s*(n*z)/π by ring]
    exact a n
  · apply le_max_of_le_right
    apply irrational_cost _ _ ht
    intro n
    rw [show (n : ℝ)*(t*z/π) = t*(n*z)/π by ring]
    exact b n

theorem bounded_charge (G : AddSubgroup ℝ) (d : ℝ) (bound : ∀ z ∈ G, z ≤ d)
    (z : ℝ) (hz : z ∈ G) : z = 0 := by
  have nonpos (x : ℝ) (h : x ∈ G) : x ≤ 0 := by
    by_contra! hpos
    obtain ⟨n,hn⟩ := exists_int_gt (d/x)
    rw [div_lt_iff₀ hpos] at hn
    have w := bound _ (G.zsmul_mem h n)
    rw [zsmul_eq_mul] at w
    exact (not_lt.mpr w) hn
  exact le_antisymm (nonpos _ hz) (neg_nonpos.mp (nonpos _ (G.neg_mem hz)))

theorem ground_sign (m z : ℝ) (h : 0 ≤ m + z) (k : 0 ≤ m - z) : |z| ≤ m := by
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem drift_cost {a b L : ℝ} (h : |a-b| ≤ L) (margin : L < 1) :
    (b = 0 → a < 1) ∧ (b = 2 → 1 < a) := by
  rw [abs_le] at h
  constructor <;> intro hb <;> linarith

def shift (w ε : ℝ) : ℝ := w / (Real.exp (w/ε) - 1)

theorem shift_bounds {w ε : ℝ} (hw : 0 < w) (he : 0 < ε) :
    0 < shift w ε ∧ shift w ε < ε := by
  have h := Real.add_one_lt_exp (div_pos hw he).ne'
  have a : w/ε < Real.exp (w/ε) - 1 := by linarith
  have b := (div_pos hw he).trans a
  unfold shift
  rw [div_lt_iff₀ b, mul_comm ε]
  exact ⟨div_pos hw b, (div_lt_iff₀ he).mp a⟩

theorem log_equation {w ε : ℝ} (hw : 0 < w) (he : 0 < ε) :
    Real.log ((w + shift w ε)/shift w ε) / w = 1/ε := by
  have hd := (shift_bounds hw he).1
  have hden : 0 < Real.exp (w/ε) - 1 := by
    have h := Real.add_one_lt_exp (div_pos hw he).ne'
    linarith [div_pos hw he]
  have q : (w + shift w ε) / shift w ε = Real.exp (w/ε) := by
    rw [div_eq_iff hd.ne']
    unfold shift
    field_simp
    ring
  rw [q, Real.log_exp]
  field_simp

theorem embedded_line {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    (A : H → H) (f g : H) (e ε : ℂ)
    (equation : A g - e • g = f) (res : ε * ⟪f,g⟫_ℂ = 1) :
    A g - ε • (InnerProductSpace.rankOne ℂ f f g) = e • g := by
  rw [InnerProductSpace.rankOne_apply,smul_smul,res,one_smul,← equation]
  abel

theorem ceiling_error (E η : ℝ) (hη : 0 < η) :
    E ≤ (⌈E/η⌉ : ℝ)*η ∧ (⌈E/η⌉ : ℝ)*η < E+η := by
  have b := mul_lt_mul_of_pos_right (Int.ceil_lt_add_one (E/η)) hη
  rw [add_mul,div_mul_cancel₀ _ hη.ne',one_mul] at b
  exact ⟨(div_le_iff₀ hη).mp (Int.le_ceil _), b⟩

theorem unavoidable_error (d a ε : ℝ)
    (hb : ∀ v : ℝ, 0 < v → d ≤ a + v + ε) : d ≤ a + ε := by
  by_contra! lt
  have p : 0 < (d-(a+ε))/2 := by linarith
  linarith [hb _ p]

end
end LetterVI.ClockTest
