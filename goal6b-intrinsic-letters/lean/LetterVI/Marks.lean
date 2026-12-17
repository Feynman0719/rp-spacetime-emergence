import LetterVI.UnitPhase
import LetterVI.Commutators
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Tactic.Linarith

namespace LetterVI.Marks

/-! Projections invisible to the mark, weighted tails and norm instability. -/
open LetterVI.Corners LetterVI.Vacuum LetterVI.UnitPhase
open Filter Set
open scoped Topology InnerProductSpace ComplexConjugate
noncomputable section

section Hilbert
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
local notation "Op" => H →L[ℂ] H

/-- The projection may have high rank. Separation removes its cross block. -/
theorem unseen_corner (Ω : H) (p : Op) (hs : star p = p) (hp : p Ω = Ω)
    (M : StarSubalgebra ℂ (Op)) (sep : ∀ x ∈ M, x Ω = 0 → x = 0)
    (inv : ∀ z : ℂ, z * conj z = 1 → ∀ x ∈ M, phase p z * x * star (phase p z) ∈ M)
    (x : Op) (hx : x ∈ M) : (1-p)*x*p = 0 := by
  obtain ⟨z,h,hz,hw,hi⟩ := third_root
  have a := inv z hi x hx
  have b := inv (conj z) (by rw [starRingEnd_self_apply, mul_comm, hi]) x hx
  rw [phase_adjoint p hs] at a
  rw [phase_adjoint p hs, starRingEnd_self_apply] at b
  have hM : (1-p)*x*p ∈ M := belongs M.toSubalgebra.toSubmodule h hz hw hi hx a b
  have z0 := sep _ (star_mem hM) (adjoint_kills Ω p x hs hp)
  simpa using congrArg star z0

theorem mark_must_reach (Ω : H) (p : Op) (hs : star p = p) (hp : p Ω = Ω)
    (M : StarSubalgebra ℂ (Op)) (sep : ∀ x ∈ M, x Ω = 0 → x = 0)
    (cyc : Dense (↑(Submodule.span ℂ (Set.range fun x : M => x.val Ω)) : Set H))
    (inv : ∀ z : ℂ, z * conj z = 1 → ∀ x ∈ M, phase p z * x * star (phase p z) ∈ M) :
    p = 1 := by
  apply ContinuousLinearMap.ext_on cyc
  rintro _ ⟨x,rfl⟩
  have eq := DFunLike.congr_fun (unseen_corner Ω p hs hp M sep inv x x.property) Ω
  simp only [mul_apply_eq_comp, sub_apply, one_apply_eq_self, zero_apply, hp] at eq
  exact (sub_eq_zero.mp eq).symm

omit [CompleteSpace H] in
theorem trivial_residual (Ω : H) (g : Op) (fix : g Ω = Ω)
    (R : Set (Op)) (comm : ∀ x ∈ R, g*x = x*g)
    (cyc : Dense (↑(Submodule.span ℂ (Set.range fun x : R => x.val Ω)) : Set H)) :
    g = 1 := by
  apply ContinuousLinearMap.ext_on cyc
  rintro _ ⟨x,rfl⟩
  have e := DFunLike.congr_fun (comm x x.property) Ω
  simpa only [mul_apply_eq_comp, one_apply_eq_self, fix] using e

omit [CompleteSpace H] in
theorem pure_column (Ω v : H) (p g : Op) (fix : g Ω = Ω)
    (comm : g*p = p*g) {c : ℂ} (hc : c ≠ 0) (prep : p Ω = c • (Ω + v)) : g v = v := by
  have e := DFunLike.congr_fun comm Ω
  simp only [mul_apply_eq_comp, prep, map_smul, map_add, fix] at e
  exact add_left_cancel (smul_right_injective H hc e)

/- A contractive approximation applied to a moving vector. -/
omit [CompleteSpace H] in
theorem apply_moving (a : ℕ → Op) (b : Op)
    (ha : ∀ n, ‖a n‖ ≤ 1) (lim : ∀ v, Tendsto (fun n => a n v) atTop (𝓝 (b v)))
    (x : ℕ → H) (y : H) (hx : Tendsto x atTop (𝓝 y)) :
    Tendsto (fun n => a n (x n)) atTop (𝓝 (b y)) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  filter_upwards [Metric.tendsto_nhds.mp hx (ε/2) (half_pos hε),
    Metric.tendsto_nhds.mp (lim y) (ε/2) (half_pos hε)] with n h1 h2
  have d : dist (a n (x n)) (a n y) < ε/2 := by
    rw [dist_eq_norm, ← map_sub]
    have s := (a n).le_of_opNorm_le (ha n) (x n-y)
    simpa only [one_mul, ← dist_eq_norm] using s.trans_lt (by
      simpa only [one_mul, ← dist_eq_norm] using h1)
  exact (dist_triangle _ (a n y) _).trans_lt (by linarith)

/-- Strong-star convergence suffices for conjugation on individual vectors. -/
theorem conjugates (a : ℕ → Op) (b x : Op)
    (ha : ∀ n, ‖a n‖ ≤ 1) (lim : ∀ v, Tendsto (fun n => a n v) atTop (𝓝 (b v)))
    (adj : ∀ v, Tendsto (fun n => star (a n) v) atTop (𝓝 (star b v))) (v : H) :
    Tendsto (fun n => (a n * x * star (a n)) v) atTop (𝓝 ((b*x*star b) v)) := by
  exact apply_moving a b ha lim _ _ ((x.continuous.tendsto _).comp (adj v))

/- A commutator witness for the limiting conjugate applies to all uniform bounds. -/
omit [CompleteSpace H] in
theorem witness_at_limit (a : ℕ → Op) (b z : Op) (v : H) (d : ℝ)
    (lim : ∀ u, Tendsto (fun n => a n u) atTop (𝓝 (b u)))
    (bd : ∀ n, ‖a n (z v) - z (a n v)‖ ≤ 2*d) :
    ‖b (z v) - z (b v)‖ ≤ 2*d := by
  have t := ((lim (z v)).sub ((z.continuous.tendsto _).comp (lim v))).norm
  exact le_of_tendsto t (Eventually.of_forall bd)

end Hilbert

theorem unit_gap (f : ℕ → ℝ) (d : ℝ) (hd : d ≤ 1)
    (limit : Tendsto f atTop (𝓝 2)) (upper : ∀ n, f n ≤ 2*d) : d = 1 := by
  have l : (2 : ℝ) ≤ 2*d := le_of_tendsto limit (Eventually.of_forall upper)
  linarith

theorem no_continuity {I A : Type*} [TopologicalSpace I] [PseudoMetricSpace A]
    (select : I → A) (i : I) (u : ℕ → I) (t : Tendsto u atTop (𝓝 i))
    (gap : ∀ n, 1 ≤ dist (select (u n)) (select i)) : ¬ContinuousAt select i := by
  intro c
  have h := (c.tendsto.comp t).dist (tendsto_const_nhds (x := select i))
  have l : (1:ℝ) ≤ dist (select i) (select i) :=
    ge_of_tendsto h (Eventually.of_forall gap)
  rw [dist_self] at l
  exact (not_le_of_gt zero_lt_one) l

theorem error_floor {A : Type*} [PseudoMetricSpace A] (x y z : A)
    (gap : 1 ≤ dist x y) : 1/2 ≤ max (dist x z) (dist y z) := by
  have h := gap.trans (dist_triangle x z y)
  rw [dist_comm z y] at h
  linarith [le_max_left (dist x z) (dist y z), le_max_right (dist x z) (dist y z)]

theorem cancel_prefix {V : Type*} [NormedAddCommGroup V] (a x y : V) :
    ‖(a+x) - (a+y)‖ ≤ ‖x‖ + ‖y‖ := by
  rw [add_sub_add_left_eq_sub]
  exact norm_sub_le _ _

theorem weighted_budget {u r s t : ℝ} (hu : u ≤ t) (hr : r ≤ 1/2) (hs : s ≤ 1/2) :
    u + r + s ≤ t + 1 := by linarith

theorem offset_transfer {k p c E : ℝ} (hc : 0 < c) (large : 2*c*k ≤ p) (ge : p ≤ c*E) :
    k + p/(2*c) ≤ E := by
  rw [← le_sub_iff_add_le', div_le_iff₀ (by linarith : 0 < 2*c)]
  nlinarith

end

end LetterVI.Marks
