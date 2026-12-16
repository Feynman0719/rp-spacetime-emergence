module
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
public import Mathlib.Topology.Instances.AddCircle.DenseSubgroup
public import Mathlib.Analysis.Normed.Operator.Extend
public import Mathlib.Analysis.InnerProductSpace.LinearMap
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Topology.Algebra.Order.Field
public import Mathlib.Algebra.Lie.Basic
public import Mathlib.Analysis.InnerProductSpace.Projection.Submodule
public import Mathlib.Analysis.Normed.Operator.LinearIsometry
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
public import Mathlib.Analysis.Normed.Module.Basic
public import Mathlib.LinearAlgebra.Matrix.Rank
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Module
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.NormNum

public import Mathlib.Tactic.IntervalCases

public section

/-!
Checked component of Part V. The statements use Mathlib objects directly.
No assumption about von Neumann algebras is introduced here.
E04–E05 use the commuting-map argument of Brešar and Zhao.
-/
namespace PartV
section Energy
variable {L W : Type*} [LieRing L] [LieAlgebra ℝ L]
  [AddCommGroup W] [Module ℝ W] [LieRingModule L W]
  (f : L →ₗ[ℝ] W) (conserve : ∀ x : L, ⁅x, f x⁆ = 0)

include conserve

theorem polar (x y : L) : ⁅x, f y⁆ = - ⁅y, f x⁆ := by
  have h := conserve (x + y)
  rw [map_add, add_lie, lie_add, lie_add, conserve, conserve, zero_add, add_zero] at h
  exact eq_neg_of_add_eq_zero_left h

theorem fourTerm (x y z w : L) :
    ⁅⁅x,z⁆, ⁅y,f w⁆⁆ + ⁅⁅y,w⁆, ⁅x,f z⁆⁆ =
    ⁅⁅x,w⁆, ⁅y,f z⁆⁆ + ⁅⁅y,z⁆, ⁅x,f w⁆⁆ := by
  have h := polar f conserve ⁅x,y⁆ ⁅z,w⁆
  rw [lie_lie x y, lie_lie z w, polar f conserve y ⁅z,w⁆,
    polar f conserve x ⁅z,w⁆, polar f conserve w ⁅x,y⁆,
    polar f conserve z ⁅x,y⁆, lie_lie z w, lie_lie z w, lie_lie x y, lie_lie x y] at h
  simp only [lie_neg, lie_sub] at h
  rw [polar f conserve w y, polar f conserve z y, polar f conserve w x,
    polar f conserve z x] at h
  simp only [lie_neg] at h
  rw [lie_lie x z, lie_lie y w, lie_lie x w, lie_lie y z]
  linear_combination (norm := module) h

/-- E04. No compactness or dimension assumption. -/
theorem bracketSwap (x y z w : L) :
    ⁅⁅x,y⁆, ⁅z,f w⁆⁆ = -⁅⁅z,w⁆, ⁅x,f y⁆⁆ := by
  have h₁ := fourTerm f conserve x y z w
  have h₂ := fourTerm f conserve x z y w
  have h₃ := fourTerm f conserve x w z y
  rw [polar f conserve z y, ← lie_skew z y, neg_lie, lie_neg] at h₂
  rw [polar f conserve w y, ← lie_skew w y, polar f conserve w z,
    ← lie_skew w z, neg_lie, neg_lie, lie_neg, lie_neg] at h₃
  linear_combination (norm := module) (1/2 : ℝ) • h₁ + (1/2 : ℝ) • h₂ + (1/2 : ℝ) • h₃

/-- E05. Vanishing of vectors killed by the derived algebra is explicit. -/
theorem energyEquivariant (faith : ∀ v : W, (∀ x y : L, ⁅⁅x,y⁆,v⁆ = 0) → v = 0)
    (x y : L) : f ⁅x,y⁆ = ⁅x, f y⁆ := by
  have hcyc (u : L) :
      ⁅⁅x,y⁆, f u⁆ + ⁅⁅y,u⁆, f x⁆ + ⁅⁅u,x⁆, f y⁆ = 0 := by
    apply faith
    intro z w
    rw [lie_add, lie_add, bracketSwap f conserve z w ⁅x,y⁆ u,
      bracketSwap f conserve z w ⁅y,u⁆ x, bracketSwap f conserve z w ⁅u,x⁆ y]
    have j : ⁅⁅x,y⁆,u⁆ + ⁅⁅y,u⁆,x⁆ + ⁅⁅u,x⁆,y⁆ = 0 := by
      rw [lie_lie x y u, ← lie_skew ⁅y,u⁆ x, ← lie_skew ⁅u,x⁆ y,
        ← lie_skew u x, lie_neg]
      abel
    rw [← neg_add, ← neg_add, ← add_lie, ← add_lie, j, zero_lie, neg_zero]
  have hzero (u : L) : ⁅u, f ⁅x,y⁆ - ⁅x, f y⁆⁆ = 0 := by
    have h := hcyc u
    rw [lie_lie x y, lie_lie y u, lie_lie u x, polar f conserve u x,
      polar f conserve x y, polar f conserve y u] at h
    simp only [lie_neg] at h
    rw [lie_sub, polar f conserve u ⁅x,y⁆, lie_lie x y, polar f conserve y u,
      polar f conserve x y, lie_neg, lie_neg]
    linear_combination (norm := module) (-1/2 : ℝ) • h
  apply sub_eq_zero.mp
  apply faith
  intro z w
  rw [lie_lie, hzero, hzero, lie_zero, lie_zero, sub_zero]
end Energy
end PartV
#print axioms PartV.polar
#print axioms PartV.fourTerm
#print axioms PartV.bracketSwap
#print axioms PartV.energyEquivariant

namespace PartV
open Filter Topology

section Scale
variable {H : Type*} [NormedAddCommGroup H] [NormedSpace ℂ H]

/-- S08, including the passage from a total family to all vectors.
The dilation parameter has already been rescaled to make the weight exp(s). -/
theorem pointSpectrumObstruction
    (D : ℝ → H ≃ₗᵢ[ℂ] H) (U : ℝ → H →L[ℂ] H)
    (atZero : ∀ x, ContinuousAt (fun t ↦ U t x) 0)
    (unit : ∀ x, U 0 x = x)
    (scale : ∀ s a x, D s (U a x) = U (Real.exp s * a) (D s x))
    (S : Set H) (total : Dense ((Submodule.span ℂ S : Submodule ℂ H) : Set H))
    (eigen : ∀ x ∈ S, ∀ s, ∃ c : ℂ, ‖c‖ = 1 ∧ D s x = c • x) :
    ∀ a, U a = ContinuousLinearMap.id ℂ H := by
  intro a
  apply ContinuousLinearMap.ext_on total
  intro x hx
  have step (s : ℝ) :
      ‖U (Real.exp s * a) x - x‖ = ‖U a x - x‖ := by
    obtain ⟨c, hc, hcx⟩ := eigen x hx s
    calc
      _ = ‖c • (U (Real.exp s * a) x - x)‖ := by rw [norm_smul, hc, one_mul]
      _ = ‖D s (U a x - x)‖ := by
        rw [smul_sub, map_sub, scale, hcx, map_smul]
      _ = _ := (D s).norm_map _
  have ht : Tendsto (fun s ↦ Real.exp s * a) atBot (𝓝 0) := by
    simpa using Real.tendsto_exp_atBot.mul_const a
  have ht' : Tendsto (fun s ↦ ‖U (Real.exp s * a) x - x‖) atBot (𝓝 0) := by
    simpa [Function.comp_def, unit] using (((atZero x).tendsto.comp ht).sub_const x).norm
  have hc : Tendsto (fun s : ℝ ↦ ‖U a x - x‖) atBot (𝓝 0) :=
    ht'.congr' (Eventually.of_forall step)
  exact sub_eq_zero.mp (norm_eq_zero.mp (tendsto_nhds_unique tendsto_const_nhds hc))
end Scale

section Finite
/-- The two strict polynomial inequalities in O18, with denominators cleared. -/
theorem jordanGaps (r : ℝ) (hr : 1 < r) :
    (r + 1)^2 < 2 * (r^2 + 1) ∧ 2 * r^2 - 1 < (2*r - 1)^2 := by
  have h : 0 < (r-1)^2 := pow_pos (sub_pos.mpr hr) 2
  constructor <;> nlinarith

/-- G03. Rank cost after deriving scalarity by covariance. -/
theorem balanceRank {n : ℕ} (hn : 2 ≤ n)
    (P Q : Matrix (Fin n) (Fin n) ℂ) (hp : P.rank = 1) (hq : Q.rank = 1)
    (c : ℂ) (hc : c ≠ 0) (hs : P+Q = c • (1 : Matrix (Fin n) (Fin n) ℂ)) :
    n = 2 := by
  have hsub : LinearMap.range (P+Q).mulVecLin ≤
      LinearMap.range P.mulVecLin ⊔ LinearMap.range Q.mulVecLin := by
    rw [Matrix.mulVecLin_add]
    rintro _ ⟨v, rfl⟩
    exact Submodule.add_mem_sup ⟨v, rfl⟩ ⟨v, rfl⟩
  have hr : (P+Q).rank ≤ P.rank + Q.rank :=
    (Submodule.finrank_mono hsub).trans (Submodule.finrank_add_le_finrank_add_finrank _ _)
  rw [hs, Matrix.rank_smul_of_mem_nonZeroDivisors _ (mem_nonZeroDivisors_of_ne_zero hc),
      Matrix.rank_one, Fintype.card_fin, hp, hq] at hr
  exact le_antisymm hr hn

/-- G06. Changing the two light coordinates with reciprocal weights fixes the form. -/
theorem lorentzBoost (t z x y a : ℝ) (ha : a ≠ 0) :
    ((a * (t+z) + (t-z)/a)/2)^2 - ((a * (t+z) - (t-z)/a)/2)^2 - x^2 - y^2 =
      t^2 - z^2 - x^2 - y^2 := by
  field_simp
  ring

/-- D05. Formation of the massive shell in positive light coordinate. -/
theorem shellInvariant (p m x y : ℝ) (hp : 0 < p) :
    ((p + (m^2+x^2+y^2)/p)/2)^2 - ((p - (m^2+x^2+y^2)/p)/2)^2
      - x^2 - y^2 = m^2 := by
  field_simp
  ring
end Finite
end PartV

#print axioms PartV.pointSpectrumObstruction
#print axioms PartV.jordanGaps
#print axioms PartV.balanceRank
#print axioms PartV.lorentzBoost
#print axioms PartV.shellInvariant


namespace PartV
section Remote
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
noncomputable local instance : InnerProductSpace ℝ H := InnerProductSpace.rclikeToReal ℂ H

/-- H03. The analytic and the positive-frequency uniqueness inputs are local
hypotheses. The Hilbert-space and invariant-subspace argument is checked here.
Membership in every U(a) K is written as membership of U(-a) x in K. -/
theorem remoteFuture
    (K : Submodule ℝ H) (cl : IsClosed (K : Set H))
    (U : ℝ → H →L[ℂ] H) (norm : ∀ v, U 0 v = v)
    (forward : ∀ t : ℝ, 0 ≤ t → ∀ v ∈ K, U t v ∈ K)
    (analytic : ∀ x y, (∀ t : ℝ, 0 ≤ t → inner ℂ y (U t x) = 0) →
                        ∀ t : ℝ, inner ℂ y (U t x) = 0)
    (positive : ∀ x y, (∀ t : ℝ, (inner ℂ y (U t x)).re = 0) →
                        inner ℂ y x = 0)
    (x : H) :
    (∀ a : ℝ, 0 ≤ a → U (-a) x ∈ K) ↔ x ∈ K ∧ Complex.I • x ∈ K := by
  have check (z : H) (h : ∀ y ∈ Kᗮ, (inner ℂ y z).re = 0) : z ∈ K := by
    have eq : Kᗮᗮ = K := (K.orthogonal_orthogonal_eq_closure).trans
      cl.submodule_topologicalClosure_eq
    rw [← eq]
    exact (Kᗮ.mem_orthogonal z).mpr h
  have test (y : H) (hy : y ∈ Kᗮ) (v : H) (hv : v ∈ K) : (inner ℂ y v).re = 0 :=
    (K.mem_orthogonal' y).mp hy v hv
  constructor
  · intro hx
    have hz : x ∈ K := by simpa [norm] using hx 0 le_rfl
    refine ⟨hz, check _ ?_⟩
    intro y hy
    have h : inner ℂ y x = 0 := by
      apply positive
      intro t
      apply test y hy
      rcases le_total 0 t with ht|ht
      · exact forward t ht x hz
      · simpa using hx (-t) (neg_nonneg.mpr ht)
    simp [inner_smul_right, h]
  · rintro ⟨hx, hi⟩ a _
    apply check
    intro y hy
    have h : ∀ t : ℝ, 0 ≤ t → inner ℂ y (U t x) = 0 := by
      intro t ht
      have h₁ := test y hy _ (forward t ht _ hx)
      have h₂ := test y hy _ (forward t ht _ hi)
      simp only [map_smul, inner_smul_right, Complex.mul_re, Complex.I_re,
                 Complex.I_im, zero_mul, one_mul, zero_sub, neg_eq_zero] at h₂
      exact Complex.ext h₁ h₂
    rw [analytic x y h]
    rfl
end Remote
end PartV
#print axioms PartV.remoteFuture

namespace PartV

/-- R03. Strict sign of the bounded window transform, after integration. -/
theorem windowSign (p T : ℝ) (hT : 0 < T) :
    let h := (p*T - Real.sin (p*T))/(T*p^2)
    (0 < p → 0 < h) ∧ (p < 0 → h < 0) ∧ (p = 0 → h = 0) := by
  dsimp only
  refine ⟨fun hp ↦ ?_, fun hp ↦ ?_, fun hp ↦ ?_⟩
  · exact div_pos (sub_pos.mpr (Real.sin_lt (mul_pos hp hT))) (by positivity)
  · have hd := mul_pos hT (sq_pos_of_ne_zero hp.ne)
    exact div_neg_of_neg_of_pos (sub_neg.mpr (Real.lt_sin
      (mul_neg_of_neg_of_pos hp hT))) hd
  · simp [hp]

/-- H05. The uniform correlation condition, expressed without suprema.
Closed real subspaces and arbitrary targets are used here. -/
theorem uniformPrediction {H : Type*} [NormedAddCommGroup H]
    [InnerProductSpace ℝ H] [CompleteSpace H]
    (K : ℕ → Submodule ℝ H) (down : Antitone K)
    (cl : ∀ n, IsClosed ((K n) : Set H)) :
    (∀ x, (∀ n, x ∈ K n) → x = 0) ↔
      (∀ x : H, ∀ ε : ℝ, 0 < ε → ∃ N, ∀ n ≥ N,
        ∀ y ∈ K n, |inner ℝ x y| ≤ ε * ‖y‖) := by
  constructor
  · intro h x ε hε
    let F : ℕ → Submodule ℝ H := fun n ↦ (K n)ᗮ
    have hF : Monotone F := fun _ _ hij ↦ Submodule.orthogonal_le (down hij)
    have dense : (⨆ n, F n).topologicalClosure = ⊤ := by
      apply Submodule.topologicalClosure_eq_top_iff.mpr
      apply eq_bot_iff.mpr
      intro y hy
      change y = 0
      apply h y
      intro n
      have hm : y ∈ (K n)ᗮᗮ :=
        (Submodule.orthogonal_le (le_iSup F n)) hy
      rwa [Submodule.orthogonal_orthogonal_eq_closure,
        (cl n).submodule_topologicalClosure_eq] at hm
    have hx : x ∈ closure ((⨆ n, F n : Submodule ℝ H) : Set H) := by
      rw [← Submodule.topologicalClosure_coe, dense]
      exact Submodule.mem_top
    obtain ⟨z,hz,hm⟩ := Metric.mem_closure_iff.mp hx ε hε
    obtain ⟨N,hN⟩ := (Submodule.mem_iSup_of_directed F hF.directed_le).mp hz
    refine ⟨N, fun n hn y hy ↦ ?_⟩
    have ho := ((K N).mem_orthogonal' z).mp hN y (down hn hy)
    rw [dist_eq_norm] at hm
    have hb := abs_real_inner_le_norm (x-z) y
    rw [inner_sub_left, ho, sub_zero] at hb
    exact hb.trans (mul_le_mul_of_nonneg_right hm.le (norm_nonneg _))
  · intro h x hx
    by_contra hne
    have hpos := norm_pos_iff.mpr hne
    obtain ⟨N,hN⟩ := h x (‖x‖/2) (by positivity)
    have ht := hN N le_rfl x (hx N)
    rw [real_inner_self_eq_norm_sq, abs_of_nonneg (sq_nonneg _)] at ht
    nlinarith [sq_pos_of_pos hpos]

end PartV
#print axioms PartV.windowSign
#print axioms PartV.uniformPrediction


namespace PartV

/-- G09, triangle in three complex coordinates, using real representatives. -/
theorem equiangular (r : ℝ) (lo : 0 ≤ r) (hi : r < 1) :
    ∃ a b : ℝ, a^2 + 2*b^2 = 1 ∧ 2*a*b+b^2 = r := by
  let s := Real.sqrt (1+2*r)
  let t := Real.sqrt (1-r)
  have hs : s^2 = 1+2*r := Real.sq_sqrt (by linarith)
  have ht : t^2 = 1-r := Real.sq_sqrt (by linarith)
  refine ⟨(s+2*t)/3,(s-t)/3,?_,?_⟩
  · linear_combination (1/3)*hs + (2/3)*ht
  · linear_combination (1/3)*hs - (1/3)*ht

/-- G09, abstract homogeneous opposition. Triangles of any overlap suffice. -/
theorem oppositionTriangle {X S : Type*} (F : X → S) (d : S → S)
    (inv : Function.Involutive d) (nf : ∀ x, F x ≠ d (F x))
    (c : X → X → ℝ)
    (tri : ∀ x y, ∃ u v w, c u v = c x y ∧ c v w = c x y ∧ c w u = c x y)
    (hom : ∀ x y u v, c u v = c x y → F y = d (F x) → F v = d (F u))
    (x y : X) : F y ≠ d (F x) := by
  intro h
  obtain ⟨u,v,w,h₁,h₂,h₃⟩ := tri x y
  have huv := hom x y u v h₁ h
  have hvw := hom x y v w h₂ h
  have hwu := hom x y w u h₃ h
  rw [hvw, huv, inv] at hwu
  exact nf u hwu

/-- G10, the two-dimensional phase interpolation identity.
Here s = sin θ, u = cos θ, a = √c, b = √(1-c) and x = cos φ. -/
theorem commonAngle (s u a b x : ℝ) (tr : s^2+u^2=1)
    (ab : a^2+b^2=1) (ph : 2*a*b*u*x=(2*a^2-1)*s) :
    a^2*u^2 + 2*a*b*u*s*x + b^2*s^2 = a^2 := by
  linear_combination a^2 * tr + s^2 * ab + s * ph

/-- G15. A two-pulse rule on pure inputs extends to every positive sum.
C abstracts the positive cone, P its rays (including zero), S the anchor ray.
Only values of U on P enter the assertion. The range monoid may be noncommutative. -/
theorem pairExtension {C A : Type*} [AddCommMonoid C] [Monoid A]
    (P S : Set C) (sub : S ⊆ P) (add : ∀ x ∈ S, ∀ y ∈ S, x+y ∈ S)
    (a r : C → C) (anch : ∀ x, a x ∈ S) (res : ∀ x, r x ∈ P)
    (split : ∀ x, a x + r x = x)
    (U : C → A)
    (clock : ∀ x ∈ S, ∀ y ∈ S, U (x+y) = U x * U y)
    (pair : ∀ x ∈ P, ∀ y ∈ P, ∀ z ∈ P, ∀ w ∈ P,
      x+y = z+w → U x * U y = U z * U w)
    (x y : C) :
    U (a (x+y)) * U (r (x+y)) = (U (a x) * U (r x)) * (U (a y) * U (r y)) := by
  let z := r x + r y
  have eq : a x + a y + a z + r z = x + y := by
    rw [add_assoc, split]
    dsimp [z]
    calc
      _ = a x + r x + (a y + r y) := by ac_rfl
      _ = x + y := by rw [split, split]
  have h₁ := add _ (anch x) _ (anch y)
  have h₂ := add _ h₁ _ (anch z)
  have step := pair _ (sub (anch (x+y))) _ (res (x+y)) _ (sub h₂) _ (res z)
    ((split (x+y)).trans eq.symm)
  have mix := pair _ (res x) _ (res y) _ (sub (anch z)) _ (res z) (split z).symm
  have swap := pair _ (res x) _ (sub (anch y)) _ (sub (anch y)) _ (res x) (add_comm _ _)
  rw [step, clock _ h₁ _ (anch z), clock _ (anch x) _ (anch y),
    mul_assoc, ← mix]
  simp only [mul_assoc]
  rw [← mul_assoc (U (r x)), swap, mul_assoc]

end PartV
#print axioms PartV.equiangular
#print axioms PartV.oppositionTriangle
#print axioms PartV.commonAngle
#print axioms PartV.pairExtension


namespace PartV
section Corner
variable {H : Type*} [NormedAddCommGroup H] [NormedSpace ℝ H]

/-- S13. The sign of the commutator is fixed by writing e v − v e.
The approximant E need not be a projection. -/
theorem tailCommBound (e E v R : H →ₗ[ℝ] H) (Ω : H) (q : ℝ)
    (hR : ∀ x, ‖R x‖ ≤ ‖x‖) (hv : ∀ x, ‖v x‖ ≤ ‖x‖)
    (hEv : ∀ x, E (v x) = v (E x)) (heR : ∀ x, e (R x) = R (e x))
    (hER : ∀ x, E (R x) = R (E x)) (mod : v Ω = q • R Ω) :
    ‖e (v Ω) - v (e Ω)‖ ≤ (1+|q|) * ‖e Ω - E Ω‖ := by
  have h : e (v Ω) - v (e Ω) = q • R (e Ω - E Ω) - v (e Ω - E Ω) := by
    have a : v (E Ω) = q • R (E Ω) := by rw [← hEv, mod, map_smul, hER]
    rw [mod, map_smul, heR, map_sub, map_sub, a, smul_sub]
    abel
  rw [h]
  apply (norm_sub_le ..).trans
  rw [norm_smul, Real.norm_eq_abs]
  linarith [hv (e Ω - E Ω),
    mul_le_mul_of_nonneg_left (hR (e Ω - E Ω)) (abs_nonneg q)]

/-- S13. Quantitative tail survival from the commutator and the product-state norm. -/
theorem cornerBound (e E v : H →ₗ[ℝ] H) (Ω : H) (q c : ℝ)
    (hc : 0 < c) (he : ∀ x, e (e x) = e x) (proj : ∀ x, ‖x - e x‖ ≤ ‖x‖)
    (hv : ∀ x, ‖v x‖ ≤ ‖x‖) (prod : ‖v (E Ω)‖ = c * ‖E Ω‖)
    (comm : ‖e (v Ω) - v (e Ω)‖ ≤ (1+|q|) * ‖e Ω - E Ω‖) :
    c * ‖e Ω‖ - (c+2+|q|) * ‖e Ω - E Ω‖ ≤ ‖e (v (e Ω))‖ := by
  have h₁ := proj (e (v Ω) - v (e Ω))
  rw [map_sub, he, sub_sub_sub_cancel_left] at h₁
  have h₂ := hv (e Ω - E Ω)
  rw [map_sub] at h₂
  linarith [norm_sub_norm_le (v (E Ω)) (v (e Ω)), norm_sub_rev (v (E Ω)) (v (e Ω)),
    norm_sub_norm_le (v (e Ω)) (e (v (e Ω))), norm_sub_rev (e (v (e Ω))) (v (e Ω)),
    mul_le_mul_of_nonneg_left (norm_sub_norm_le (e Ω) (E Ω)) hc.le]
end Corner
end PartV
#print axioms PartV.tailCommBound
#print axioms PartV.cornerBound


namespace PartV

open Filter Topology

/-- T10, the logarithmic scale. Here x j will be Λ_j^(-2). -/
theorem logRatio (x : ℕ → ℝ) (pos : ∀ j, 0 < x j) (conv : Tendsto x atTop (𝓝 0)) :
    Tendsto (fun j ↦ Real.log (1 + x j) / x j) atTop (𝓝 1) := by
  have lo : Tendsto (fun j ↦ (1 + x j)⁻¹) atTop (𝓝 1) := by
    simpa using (conv.const_add 1).inv₀ (by norm_num)
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le lo tendsto_const_nhds ?_ ?_
  · intro j
    have hj := pos j
    rw [le_div_iff₀ hj]
    calc
      _ = 1 - (1 + x j)⁻¹ := by field_simp; ring
      _ ≤ _ := Real.one_sub_inv_le_log_of_pos (by positivity)
  · intro j
    have hj := pos j
    rw [div_le_iff₀ hj]
    linarith [Real.log_le_sub_one_of_pos (show 0 < 1 + x j by positivity)]

/-- T10, the only analytic input left after the arc bounds is ratio convergence.
The second conclusion includes arbitrary superquadratic degree growth. -/
theorem filterCrossover (x d : ℕ → ℝ) (n : ℕ → ℕ) (pos : ∀ j, 0 < x j)
    (conv : Tendsto x atTop (𝓝 0))
    (ratio : Tendsto (fun j ↦ d j * (1 + x j)^(n j)) atTop (𝓝 1)) :
    (∀ τ : ℝ, Tendsto (fun j ↦ n j * x j) atTop (𝓝 τ) →
      Tendsto d atTop (𝓝 (Real.exp (-τ)))) ∧
    (Tendsto (fun j ↦ n j * x j) atTop atTop → Tendsto d atTop (𝓝 0)) := by
  have ell := logRatio x pos conv
  have factor : ∀ j, (d j * (1 + x j)^(n j)) *
      Real.exp (-(n j * x j * (Real.log (1 + x j) / x j))) = d j := by
    intro j
    have hj := pos j
    have aux : (n j : ℝ) * x j * (Real.log (1 + x j) / x j) =
        (n j : ℝ) * Real.log (1 + x j) := by field_simp
    rw [aux, Real.exp_neg, Real.exp_nat_mul, Real.exp_log (by positivity),
        mul_assoc, mul_inv_cancel₀ (by positivity), mul_one]
  constructor
  · intro τ h
    have lim := (ratio.mul (Real.continuous_exp.continuousAt.tendsto.comp (h.mul ell).neg)).congr' (Eventually.of_forall factor)
    simpa only [mul_one, one_mul] using lim
  · intro h
    have lim := (ratio.mul (Real.tendsto_exp_atBot.comp
      (tendsto_neg_atTop_atBot.comp (h.atTop_mul_pos zero_lt_one ell)))).congr'
        (Eventually.of_forall factor)
    simpa only [mul_zero] using lim
end PartV
#print axioms PartV.logRatio
#print axioms PartV.filterCrossover

namespace PartV

/-- I08, I17. V is a real space of words. The two columns at the
vacuum and the recovered vector need not be individually injective. -/
theorem realPhaseExtension {V H : Type*} [AddCommGroup V] [Module ℝ V]
    [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]
    (a b : V →ₗ[ℝ] H) (total : DenseRange a)
    (equ : ∀ v, ‖b v‖ = ‖a v‖) (right : ∀ v, inner ℝ (b v) (a v) = 0) :
    ∃! J : H →ₗᵢ[ℝ] H, (∀ v, J (a v) = b v) ∧ (∀ x, J (J x) = -x) ∧
      ∀ (L : H →L[ℝ] H) (r : V → V), (∀ v, L (a v) = a (r v)) →
        (∀ v, L (b v) = b (r v)) → ∀ x, J (L x) = L (J x) := by
  let J : H →ₗᵢ[ℝ] H := b.extendOfIsometry total equ
  have col (v : V) : J (a v) = b v := LinearMap.extendOfIsometry_eq b total equ v
  have ortho (x : H) : inner ℝ (J x) x = 0 := by
    refine total.induction_on (p := fun y ↦ inner ℝ (J y) y = 0) x
      (isClosed_eq (J.continuous.inner continuous_id) continuous_const) ?_
    intro v
    rw [col, right]
  have skew (x y : H) : inner ℝ (J x) y + inner ℝ (J y) x = 0 := by
    have tmp := ortho (x+y)
    rw [map_add, inner_add_left, inner_add_right, inner_add_right, ortho, ortho,
      zero_add, add_zero] at tmp
    exact tmp
  refine ⟨J, ⟨col, ?_, ?_⟩, ?_⟩
  · intro x
    refine ext_inner_right ℝ fun y ↦ ?_
    rw [inner_neg_left]
    have h := skew (J x) y
    rw [J.inner_map_map, real_inner_comm x y] at h
    exact eq_neg_of_add_eq_zero_left h
  · intro L r ha hb x
    refine total.induction_on (p := fun y ↦ J (L y) = L (J y)) x
      (isClosed_eq (J.continuous.comp L.continuous) (L.continuous.comp J.continuous)) ?_
    intro v
    rw [ha, col, col, hb]
  · rintro U ⟨hv,_,_⟩
    exact (b.extendOfIsometry_unique total equ U (LinearMap.ext hv)).symm

end PartV
#print axioms PartV.realPhaseExtension

namespace PartV

/-- E25. Stationarity of a strictly positive column turns the sum
of conditional variances into pointwise equality of the columns. -/
theorem stationaryColumns {ι : Type*} [Fintype ι] (A : ι → ι → ℝ) (b : ι → ℝ)
    (pos : ∀ j, 0 < b j)
    (nn : ∀ i j, 0 ≤ A i j)
    (col : ∀ j, ∑ i, A i j = 1)
    (fixb : ∀ i, ∑ j, A i j * b j = b i)
    (idem : ∀ k j, ∑ i, A k i * A i j = A k j)
    (i j : ι) (edge : 0 < A i j) : ∀ k, A k i = A k j := by
  intro k
  let z := fun v u ↦ b v * A u v * (A k u - A k v)^2
  have nnz (v u : ι) : 0 ≤ z v u :=
    mul_nonneg (mul_nonneg (pos v).le (nn u v)) (sq_nonneg _)
  have row (v : ι) : (∑ u, z v u) =
      (∑ u, A u v * b v * A k u ^ 2) - b v * A k v ^ 2 := by
    calc
      _ = (∑ u, A u v * b v * A k u ^ 2) -
          2*b v*A k v*(∑ u, A k u * A u v) +
          b v*A k v ^ 2*(∑ u, A u v) := by
            simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
            refine Finset.sum_congr rfl (fun u _ ↦ ?_)
            dsimp [z]
            ring
      _ = _ := by rw [idem, col]; ring
  have van : ∑ v, ∑ u, z v u = 0 := by
    simp_rw [row]
    rw [Finset.sum_sub_distrib, sub_eq_zero, Finset.sum_comm]
    refine Finset.sum_congr rfl (fun u _ ↦ ?_)
    rw [← Finset.sum_mul, fixb]
  have vz := (Finset.sum_eq_zero_iff_of_nonneg
    (fun v _ ↦ Finset.sum_nonneg (fun u _ ↦ nnz v u))).mp van j (Finset.mem_univ _)
  have ez := (Finset.sum_eq_zero_iff_of_nonneg
    (fun u _ ↦ nnz j u)).mp vz i (Finset.mem_univ _)
  exact sub_eq_zero.mp (sq_eq_zero_iff.mp
    ((mul_eq_zero.mp ez).resolve_left (mul_pos (pos j) edge).ne'))

/-- E26. For each ordered pair at least one of two stochastic
projections has a positive edge. Their column relations cannot
both be nontrivial equivalence relations. -/
theorem complementaryReadouts {ι : Type*} [Fintype ι] (A B : ι → ι → ℝ) (b : ι → ℝ)
    (pos : ∀ j, 0 < b j)
    (an : ∀ i j, 0 ≤ A i j) (bn : ∀ i j, 0 ≤ B i j)
    (ac : ∀ j, ∑ i, A i j = 1) (bc : ∀ j, ∑ i, B i j = 1)
    (af : ∀ i, ∑ j, A i j * b j = b i) (bf : ∀ i, ∑ j, B i j * b j = b i)
    (ai : ∀ k j, ∑ i, A k i * A i j = A k j)
    (bi : ∀ k j, ∑ i, B k i * B i j = B k j)
    (joint : ∀ i j, b i ≤ A i j + B i j) :
    (∀ i j k, A k i = A k j) ∨ (∀ i j k, B k i = B k j) := by
  have one (i j : ι) (h : ¬∀ k, A k i = A k j) : ∀ k, B k i = B k j := by
    have hx : ¬ 0 < A i j := fun e ↦ h (stationaryColumns A b pos an ac af ai i j e)
    exact stationaryColumns B b pos bn bc bf bi i j (by linarith [pos i, joint i j])
  by_cases h : ∀ i j k, A k i = A k j
  · exact Or.inl h
  right
  push Not at h
  obtain ⟨u, v, w, dif⟩ := h
  intro i j k
  by_cases eq : ∀ t, A t i = A t j
  · have third : ∃ q, ¬∀ t, A t i = A t q := by
      by_contra! same
      exact dif ((same u w).symm.trans (same v w))
    obtain ⟨q, nq⟩ := third
    exact (one i q nq k).trans (one j q (fun hj ↦ nq
      (fun t ↦ (eq t).trans (hj t))) k).symm
  · exact one i j eq k

end PartV
#print axioms PartV.stationaryColumns
#print axioms PartV.complementaryReadouts


namespace PartV

/-- G26--28. Two times suffice for a condition whose validity set is a closed subgroup. -/
theorem twoTimes (P : ℝ → Prop) (c : IsClosed {t | P t})
    (z : P 0) (add : ∀ x y, P x → P y → P (x+y)) (neg : ∀ x, P x → P (-x))
    (one : P 1) (t : ℝ) (irr : Irrational t) (ht : P t) : ∀ x, P x := by
  let S : AddSubgroup ℝ := {
    carrier := {x | P x}
    zero_mem' := z
    add_mem' := by intro a b; exact add a b
    neg_mem' := by intro a; exact neg a }
  have sub : AddSubgroup.closure ({t,1} : Set ℝ) ≤ S :=
    (AddSubgroup.closure_le S).mpr (Set.pair_subset_iff.mpr ⟨ht,one⟩)
  have h : Dense (AddSubgroup.closure ({t,1} : Set ℝ) : Set ℝ) :=
    dense_addSubgroupClosure_pair_iff.mpr (by simpa using irr)
  exact fun x ↦ c.closure_subset (h.mono (show _ ⊆ (S : Set ℝ) from sub) x)

/-- G26. Opposite generators have reciprocal modular weights. The two
equal-time commutations follow by rotating the two antipodal comparisons. -/
theorem pulseDilation {G : Type*} [Group G] [TopologicalSpace G] [T2Space G]
    [ContinuousMul G] (A B : ℝ → G) (D : ℝ → G →* G)
    (left : ∀ r, 0 < r → ∀ a, D r (A a) = A (r*a))
    (right : ∀ r, 0 < r → ∀ b, D r (B b) = B (b/r))
    (a0 : A 0 = 1) (b0 : B 0 = 1) (cont : Continuous B)
    (negA : ∀ a, A (-a) = (A a)⁻¹) (negB : ∀ b, B (-b) = (B b)⁻¹)
    (addB : ∀ b t, B (b+t) = B b * B t)
    (one : Commute (A 1) (B 1)) (t : ℝ) (ht : 0 < t)
    (length : t^2 = Real.sqrt 2) (second : Commute (A t) (B t)) :
    Irrational t ∧ ∀ a b, Commute (A a) (B b) := by
  have irr : Irrational (t^2) := length.symm ▸ irrational_sqrt_two
  refine ⟨Irrational.of_pow 2 irr, ?_⟩
  have h2 := second.map (D t⁻¹)
  rw [left _ (inv_pos.mpr ht), inv_mul_cancel₀ ht.ne', right _ (inv_pos.mpr ht),
      div_inv_eq_mul, ← pow_two] at h2
  have aux : ∀ b, Commute (A 1) (B b) := by
    have c : IsClosed {b | Commute (A 1) (B b)} :=
      isClosed_eq (continuous_const.mul cont) (cont.mul continuous_const)
    refine twoTimes _ c (by rw [b0]; exact Commute.one_right _)
      (fun x y hx hy ↦ ?_) (fun x hx ↦ ?_) one (t^2) irr h2
    · rw [addB]; exact hx.mul_right hy
    · rw [negB]; exact hx.inv_right
  have positive (a b : ℝ) (h : 0 < a) : Commute (A a) (B b) := by
    have hc := (aux (b*a)).map (D a)
    rwa [left _ h, mul_one, right _ h, mul_div_cancel_right₀ _ h.ne'] at hc
  intro a b
  rcases lt_trichotomy a 0 with h|h|h
  · have hc := positive (-a) b (neg_pos.mpr h)
    rw [negA] at hc
    simpa only [inv_inv] using hc.inv_left
  · rw [h,a0]; exact Commute.one_left _
  · exact positive a b h

end PartV
#print axioms PartV.twoTimes
#print axioms PartV.pulseDilation

namespace PartV

/-- O30. A bilinear form alternating on product inputs vanishes if both
partial forms have the same transpose sign, whether +1 or -1.
No basis or dimension is needed for the coefficient argument. -/
theorem squareParity {V : Type*} (F : V → V → V → V → ℂ) (s : ℂ)
    (parity : s*s = 1)
    (first : ∀ a b c d, F c b a d = s*F a b c d)
    (second : ∀ a b c d, F a d c b = s*F a b c d)
    (alt : ∀ a b c d, F c d a b = -F a b c d) :
    ∀ a b c d, F a b c d = 0 := by
  intro a b c d
  have h := alt a b c d
  rw [first,second,← mul_assoc,parity,one_mul] at h
  linear_combination h / 2

/-- O32. The fixed-point premise is local to the prescribed closed ball.
An approximating coordinate map covers the smaller ball exactly. -/
theorem innerBall {V : Type*} [NormedAddCommGroup V] (r : ℝ) (F : V → V)
    (cont : ContinuousOn F (Metric.closedBall 0 r))
    (err : ∀ x, ‖x‖ ≤ r → ‖x - F x‖ ≤ r/2)
    (brouwer : ∀ g : V → V, ContinuousOn g (Metric.closedBall 0 r) →
        (∀ x, ‖x‖ ≤ r → ‖g x‖ ≤ r) → ∃ x, ‖x‖ ≤ r ∧ g x = x) :
    ∀ y : V, ‖y‖ ≤ r/2 → ∃ x, ‖x‖ ≤ r ∧ F x = y := by
  intro y hy
  obtain ⟨x,hx,eq⟩ := brouwer (fun z ↦ y+(z-F z))
    (continuousOn_const.add (continuousOn_id.sub cont)) (by
      intro z hz
      exact (norm_add_le _ _).trans (by linarith [err z hz]))
  refine ⟨x,hx,?_⟩
  have e : y+(x-F x)=x := eq
  rw [add_sub_left_comm] at e
  have diff : y - F x = 0 := add_left_cancel (e.trans (add_zero x).symm)
  exact (sub_eq_zero.mp diff).symm

/-- O35. The two slices of one isometry give scalar operator identities.
Nonproportional unitary channels force orthogonal input programs. -/
theorem programOrthogonality {V P E : Type*}
    [NormedAddCommGroup P] [InnerProductSpace ℂ P]
    [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (a b : P) (u v : E) (gram cross : V → V → ℂ)
    (nonzero : ∃ x, gram x x ≠ 0)
    (distinct : ¬ ∃ c : ℂ, ∀ x y, cross x y = c * gram x y)
    (iso : ∀ x y, inner ℂ a b * gram x y = inner ℂ u v * cross x y) :
    inner ℂ a b = 0 ∧ inner ℂ u v = 0 := by
  have e : inner ℂ u v = 0 := by
    by_contra ne
    apply distinct
    refine ⟨inner ℂ a b / inner ℂ u v, ?_⟩
    intro x y
    rw [div_mul_eq_mul_div,eq_div_iff ne,mul_comm,← iso]
  obtain ⟨x,hx⟩ := nonzero
  have m := iso x x
  rw [e,zero_mul] at m
  exact ⟨(mul_eq_zero.mp m).resolve_right hx,e⟩

end PartV
#print axioms PartV.squareParity
#print axioms PartV.innerBall
#print axioms PartV.programOrthogonality

namespace PartV

/-- G32. The residual unitary fixes a cyclic family if it fixes the vacuum,
commutes with the shifts, and commutes with the zero-time letters. -/
theorem residualIdentity {H ι : Type*} [NormedAddCommGroup H] [NormedSpace ℂ H]
    (U : ℝ → H ≃ₗᵢ[ℂ] H) (Z : H →L[ℂ] H) (X : ι → H →L[ℂ] H)
    (Ω : H) (fix : Z Ω = Ω)
    (shifts : ∀ t ξ, Z (U t ξ) = U t (Z ξ))
    (base : ∀ i ξ, Z (X i ξ) = X i (Z ξ))
    (v : List (ι × ℝ) → H) (nil : v [] = Ω)
    (cons : ∀ i t w, v ((i,t)::w) = U t (X i ((U t).symm (v w))))
    (cyclic : Dense ((Submodule.span ℂ (Set.range v) : Submodule ℂ H) : Set H)) :
    Z = ContinuousLinearMap.id ℂ H := by
  have inv (t : ℝ) (ξ : H) : Z ((U t).symm ξ) = (U t).symm (Z ξ) := by
    apply (U t).injective
    rw [← shifts, LinearIsometryEquiv.apply_symm_apply, LinearIsometryEquiv.apply_symm_apply]
  apply ContinuousLinearMap.ext_on cyclic
  rintro _ ⟨w,rfl⟩
  change Z (v w) = v w
  induction w with
  | nil => rw [nil,fix]
  | cons p w ih =>
    obtain ⟨i,t⟩ := p
    rw [cons,shifts,base,inv,ih]

end PartV
#print axioms PartV.residualIdentity

namespace PartV

/-- G34. Extend multiplication from perpendicular pairs to the whole group.
The second decomposition is the G33 decomposition of the positive factor
with the final two rotations already multiplied together. -/
theorem polarMultiplication {G H D : Type*} [Group G] [Group H]
    (R : Subgroup G) (b : D → ℝ → G) (ortho : D → D → Prop) (V : G → H)
    (polar : ∀ g : G, ∃ u s k, k ∈ R ∧ g = b u s * k)
    (axial : ∀ u h, ∃ v a t k, ortho u v ∧ k ∈ R ∧ h = b u a * b v t * k)
    (add : ∀ u s a, b u s * b u a = b u (s+a))
    (boost : ∀ u s a, V (b u (s+a)) = V (b u s) * V (b u a))
    (left : ∀ k ∈ R, ∀ g, V (k*g) = V k * V g)
    (right : ∀ k ∈ R, ∀ g, V (g*k) = V g * V k)
    (pairs : ∀ u v, ortho u v → ∀ s t, V (b u s * b v t) = V (b u s) * V (b v t)) :
    ∀ g h, V (g*h) = V g * V h := by
  have extend : ∀ u s h, V (b u s * h) = V (b u s) * V h := by
    intro u s h
    obtain ⟨v,a,t,k,o,mem,rfl⟩ := axial u h
    rw [← mul_assoc, ← mul_assoc, add, right k mem, pairs u v o, boost,
        right k mem, pairs u v o]
    simp only [mul_assoc]
  intro g h
  obtain ⟨u,s,k,mem,rfl⟩ := polar g
  rw [mul_assoc, extend, left k mem, right k mem, mul_assoc]

/-- D21. The time component of the palindrome of three real boosts
agrees with the half-angle identity obtained from its spinor trace. -/
theorem palindromeTime (c d b a : ℝ) (unit : c^2-d^2=1) (double : b=2*a^2-1) :
    c^2*b + d^2 = 2*(c*a)^2-1 := by
  rw [double]
  linear_combination -unit

/-- D21. Use D20 for the half-angle. The residual phase is nonzero
and is too small to be a nonzero full turn at s=t=1/2. -/
theorem palindromePhase (s t r y : ℝ) (s0 : 0 < s) (t0 : 0 < t)
    (r0 : 0 ≤ r) (y0 : 0 < y) (ys : y < s)
    (lo : s^2+(t/2)^2 < (r/2)^2) (hi : r/2 < s+t/2) :
    0 < r^2-2*s^2-t^2-2*s*y ∧ r^2-2*s^2-t^2-2*s*y < 2*s^2+4*s*t := by
  have x : 0 < (2*s+t-r)*(2*s+t+r) := mul_pos (by linarith) (by linarith)
  constructor
  · linarith [mul_pos s0 (sub_pos.mpr ys)]
  · linarith [mul_pos s0 y0]

end PartV
#print axioms PartV.polarMultiplication
#print axioms PartV.palindromeTime
#print axioms PartV.palindromePhase

namespace PartV
theorem midpointPowers (a b c : ℝ) (hb : 0 ≤ b) (ha : b ≤ a) (hc : a + b = c+c)
    (j : ℕ) : c^j+c^j ≤ a^j+b^j := by
  have c0 : 0 ≤ c := by linarith
  induction j with
  | zero => simp
  | succ j ih =>
    have dif := mul_nonneg (sub_nonneg.mpr ha)
      (sub_nonneg.mpr (pow_le_pow_left₀ hb ha j))
    have times := mul_le_mul_of_nonneg_right ih c0
    simp only [pow_succ]
    linarith [congrArg (fun t : ℝ ↦ t * (a^j+b^j)) hc]

/-- D20 by strict convexity of the power series as a function of the squared argument. -/
theorem strictHyperbolic (s t r : ℝ) (ps : 0 < s) (pt : 0 < t) (pr : 0 ≤ r)
    (angle : Real.cosh r = Real.cosh s * Real.cosh t) :
    s^2 + t^2 < r^2 ∧ r < s+t := by
  let q := Real.sqrt (s^2+t^2)
  have q0 : 0 ≤ q := Real.sqrt_nonneg _
  have eq : q^2 = s^2+t^2 := Real.sq_sqrt (by positivity)
  have mid : (s+t)^2+(s-t)^2 = q^2+q^2 := by rw [eq]; ring
  have sep : (s-t)^2 < (s+t)^2 := by linarith [mul_pos ps pt]
  have l := (Real.hasSum_cosh q).add (Real.hasSum_cosh q)
  have h := (Real.hasSum_cosh (s+t)).add (Real.hasSum_cosh (s-t))
  have cmp : Real.cosh q + Real.cosh q < Real.cosh (s+t) + Real.cosh (s-t) := by
    rw [← l.tsum_eq, ← h.tsum_eq]
    apply Summable.tsum_lt_tsum (i := 2) _ _ l.summable h.summable
    · intro n
      dsimp
      rw [← add_div,← add_div, pow_mul,pow_mul,pow_mul]
      exact div_le_div_of_nonneg_right (midpointPowers _ _ _ (sq_nonneg _) sep.le mid n)
        (by positivity)
    · dsimp
      rw [← add_div,← add_div, show q^4 = (q^2)^2 by ring]
      apply div_lt_div_of_pos_right _ (by positivity)
      rw [eq]
      linarith [mul_pos (sq_pos_of_pos ps) (sq_pos_of_pos pt)]
  rw [Real.cosh_add, Real.cosh_sub] at cmp
  have qr : q < r :=
    (Real.cosh_strictMonoOn.lt_iff_lt q0 pr).mp (by linarith)
  constructor
  · rw [← eq]
    exact pow_lt_pow_left₀ qr q0 (by decide)
  · apply (Real.cosh_strictMonoOn.lt_iff_lt pr (show 0 ≤ s+t by positivity)).mp
    rw [angle,Real.cosh_add]
    exact lt_add_of_pos_right _ (mul_pos (Real.sinh_pos_iff.mpr ps) (Real.sinh_pos_iff.mpr pt))
end PartV
#print axioms PartV.midpointPowers
#print axioms PartV.strictHyperbolic


namespace LeanIV.Part5

/- The recurrence uses real scalars. All entries below are exact rationals. -/
noncomputable def legPair (x : ℝ) : ℕ → ℝ × ℝ
  | 0 => (1,x)
  | n+1 =>
    let a := legPair x n
    (a.2, ((2*(n:ℝ)+3)*x*a.2 - (n+1)*a.1)/(n+2))

noncomputable def leg (x : ℝ) (n : ℕ) := (legPair x n).1

theorem legStep (x : ℝ) (n : ℕ) :
    leg x (n+2) = ((2*(n:ℝ)+3)*x*leg x (n+1) - (n+1)*leg x n)/(n+2) := by
  simp only [leg, legPair]

theorem tableZ :
    leg 0 0 = 1 ∧
    leg 0 1 = 0 ∧
    leg 0 2 = -1/2 ∧
    leg 0 3 = 0 ∧
    leg 0 4 = 3/8 ∧
    leg 0 5 = 0 ∧
    leg 0 6 = -5/16 ∧
    leg 0 7 = 0 ∧
    leg 0 8 = 35/128 ∧
    leg 0 9 = 0 ∧
    leg 0 10 = -63/256 ∧
    leg 0 11 = 0 ∧
    leg 0 12 = 231/1024 ∧
    leg 0 13 = 0 ∧
    leg 0 14 = -429/2048 ∧
    leg 0 15 = 0 := by
  have h0 : leg 0 0 = 1 := by rfl
  have h1 : leg 0 1 = 0 := by rfl
  have h2 : leg 0 2 = -1/2 := by rw [legStep 0 0, h1, h0]; norm_num
  have h3 : leg 0 3 = 0 := by rw [legStep 0 1, h2, h1]; norm_num
  have h4 : leg 0 4 = 3/8 := by rw [legStep 0 2, h3, h2]; norm_num
  have h5 : leg 0 5 = 0 := by rw [legStep 0 3, h4, h3]; norm_num
  have h6 : leg 0 6 = -5/16 := by rw [legStep 0 4, h5, h4]; norm_num
  have h7 : leg 0 7 = 0 := by rw [legStep 0 5, h6, h5]; norm_num
  have h8 : leg 0 8 = 35/128 := by rw [legStep 0 6, h7, h6]; norm_num
  have h9 : leg 0 9 = 0 := by rw [legStep 0 7, h8, h7]; norm_num
  have h10 : leg 0 10 = -63/256 := by rw [legStep 0 8, h9, h8]; norm_num
  have h11 : leg 0 11 = 0 := by rw [legStep 0 9, h10, h9]; norm_num
  have h12 : leg 0 12 = 231/1024 := by rw [legStep 0 10, h11, h10]; norm_num
  have h13 : leg 0 13 = 0 := by rw [legStep 0 11, h12, h11]; norm_num
  have h14 : leg 0 14 = -429/2048 := by rw [legStep 0 12, h13, h12]; norm_num
  have h15 : leg 0 15 = 0 := by rw [legStep 0 13, h14, h13]; norm_num
  exact ⟨h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15⟩

theorem tableX :
    leg (1/2) 0 = 1 ∧
    leg (1/2) 1 = 1/2 ∧
    leg (1/2) 2 = -1/8 ∧
    leg (1/2) 3 = -7/16 ∧
    leg (1/2) 4 = -37/128 ∧
    leg (1/2) 5 = 23/256 ∧
    leg (1/2) 6 = 331/1024 ∧
    leg (1/2) 7 = 457/2048 ∧
    leg (1/2) 8 = -2413/32768 ∧
    leg (1/2) 9 = -17557/65536 ∧
    leg (1/2) 10 = -49343/262144 ∧
    leg (1/2) 11 = 33487/524288 ∧
    leg (1/2) 12 = 980431/4194304 ∧
    leg (1/2) 13 = 1390867/8388608 ∧
    leg (1/2) 14 = -1918429/33554432 ∧
    leg (1/2) 15 = -14094103/67108864 := by
  have h0 : leg (1/2) 0 = 1 := by rfl
  have h1 : leg (1/2) 1 = 1/2 := by rfl
  have h2 : leg (1/2) 2 = -1/8 := by rw [legStep (1/2) 0, h1, h0]; norm_num
  have h3 : leg (1/2) 3 = -7/16 := by rw [legStep (1/2) 1, h2, h1]; norm_num
  have h4 : leg (1/2) 4 = -37/128 := by rw [legStep (1/2) 2, h3, h2]; norm_num
  have h5 : leg (1/2) 5 = 23/256 := by rw [legStep (1/2) 3, h4, h3]; norm_num
  have h6 : leg (1/2) 6 = 331/1024 := by rw [legStep (1/2) 4, h5, h4]; norm_num
  have h7 : leg (1/2) 7 = 457/2048 := by rw [legStep (1/2) 5, h6, h5]; norm_num
  have h8 : leg (1/2) 8 = -2413/32768 := by rw [legStep (1/2) 6, h7, h6]; norm_num
  have h9 : leg (1/2) 9 = -17557/65536 := by rw [legStep (1/2) 7, h8, h7]; norm_num
  have h10 : leg (1/2) 10 = -49343/262144 := by rw [legStep (1/2) 8, h9, h8]; norm_num
  have h11 : leg (1/2) 11 = 33487/524288 := by rw [legStep (1/2) 9, h10, h9]; norm_num
  have h12 : leg (1/2) 12 = 980431/4194304 := by rw [legStep (1/2) 10, h11, h10]; norm_num
  have h13 : leg (1/2) 13 = 1390867/8388608 := by rw [legStep (1/2) 11, h12, h11]; norm_num
  have h14 : leg (1/2) 14 = -1918429/33554432 := by rw [legStep (1/2) 12, h13, h12]; norm_num
  have h15 : leg (1/2) 15 = -14094103/67108864 := by rw [legStep (1/2) 13, h14, h13]; norm_num
  exact ⟨h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15⟩


noncomputable def envelope (x : ℝ) (n : ℕ) :=
  leg x (n+1)^2 + leg x n^2 - 2*x*leg x (n+1)*leg x n

theorem envelopeStep (x : ℝ) (n : ℕ) :
    envelope x (n+1) ≤ envelope x n := by
  let a : ℝ := ((n:ℝ)+1)/(n+2)
  have e : envelope x (n+1) =
      (1-x^2)*leg x (n+1)^2 + a^2 * (leg x n - x*leg x (n+1))^2 := by
    unfold envelope a
    rw [legStep x n]
    field_simp
    ring
  have ha : a ≤ 1 := by unfold a; apply (div_le_one (by positivity)).mpr; linarith
  have hz : 0 ≤ a := by unfold a; positivity
  rw [e]
  unfold envelope
  linarith [mul_nonneg (show 0 ≤ 1-a^2 by nlinarith)
    (sq_nonneg (leg x n - x*leg x (n+1)))]

theorem envelopeTail (x : ℝ) (n : ℕ) (hn : 15 ≤ n) :
    (1 - x^2) * leg x n ^ 2 ≤ envelope x 14 := by
  obtain ⟨m,rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show n ≠ 0 by omega)
  apply le_trans _ (antitone_nat_of_succ_le (envelopeStep x) (show 14 ≤ m by omega))
  unfold envelope
  linarith [sq_nonneg (leg x m - x * leg x (m+1))]

noncomputable def gap (j : ℕ) := 1 + leg 0 j - 2 * leg (1/2) j

theorem tails (n : ℕ) (hn : 15 ≤ n) :
    |leg 0 n| < 1/4 ∧ |leg (1/2) n| < 457/2048 := by
  have h₁ := envelopeTail 0 n hn
  have h₂ := envelopeTail (1/2) n hn
  norm_num [envelope, tableZ, tableX] at h₁ h₂
  constructor
  · rw [abs_lt]; constructor <;> nlinarith
  · rw [abs_lt]; constructor <;> nlinarith

theorem oddZero (m : ℕ) : leg 0 (2*m+1) = 0 := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [show 2*(m+1)+1 = 2*m+1+2 by omega, legStep, ih]
    ring

theorem oddGap (n : ℕ) (hn : 3 ≤ n) (ho : Odd n) : 567/1024 ≤ gap n := by
  obtain ⟨m,rfl⟩ := ho
  unfold gap
  rw [oddZero]
  by_cases h : 15 ≤ 2*m+1
  · linarith [(abs_lt.mp (tails _ h).2).2]
  have hm : m ≤ 6 := by omega
  have hl : 1 ≤ m := by omega
  interval_cases m <;> norm_num [tableX]

theorem fullGap (n : ℕ) (hn : 2 ≤ n) : 21/512 ≤ gap n := by
  by_cases h : 15 ≤ n
  · obtain ⟨z,x⟩ := tails n h
    unfold gap
    linarith [(abs_lt.mp z).1, (abs_lt.mp x).2]
  have hu : n ≤ 14 := by omega
  interval_cases n <;> norm_num [gap, tableZ, tableX]

theorem sharpFactors :
    leg (1/2) 7 = 457/2048 ∧ gap 7 = 567/1024 ∧ gap 6 = 21/512 ∧
    1/(4*gap 7) = 256/567 ∧ 1/(4*gap 6) = 128/21 := by
  norm_num [gap, tableX, tableZ]

theorem optimalOdd (C : ℝ) :
    (∀ n : ℕ, 3 ≤ n → Odd n → 1 ≤ C * (4 * gap n)) ↔ 256/567 ≤ C := by
  constructor
  · intro h
    have e := h 7 (by decide) (by decide)
    rw [sharpFactors.2.1] at e
    linarith
  · intro h n hn ho
    nlinarith [oddGap n hn ho]

theorem optimalFull (C : ℝ) :
    (∀ n : ℕ, 2 ≤ n → 1 ≤ C * (4 * gap n)) ↔ 128/21 ≤ C := by
  constructor
  · intro h
    have e := h 6 (by decide)
    rw [sharpFactors.2.2.1] at e
    linarith
  · intro h n hn
    nlinarith [fullGap n hn]


/-- Conditional averaging at a fixed direction. The equatorial and two
circle marginals are hypotheses on the averaging operator. -/
theorem circleAverage {I : Type*} (A : (I → ℝ) →ₗ[ℝ] ℝ)
    (b c d : I → ℝ) (r t D : ℝ)
    (unit : A (fun _ => r) = r) (equator : A b = 0)
    (first : A c = t) (second : A d = t)
    (contract : ∀ f, (∀ i, |f i| ≤ D) → |A f| ≤ D)
    (defects : ∀ i, |r + b i - c i - d i| ≤ D) :
    |r - 2*t| ≤ D := by
  have e := contract ((fun _ => r) + b - c - d) defects
  rw [map_sub, map_sub, map_add, unit, equator, first, second] at e
  convert e using 2
  ring

theorem twoSteps {S : Type*} (T : (S → ℝ) →ₗ[ℝ] (S → ℝ)) (r : S → ℝ)
    (D : ℝ) (h : ∀ u, |r u - 2*T r u| ≤ D)
    (contract : ∀ f, (∀ i, |f i| ≤ D) → ∀ i, |T f i| ≤ D)
    (u : S) : |r u| ≤ 3*D + 4*|T (T r) u| := by
  have e := contract (r - (2:ℝ) • T r) h u
  rw [map_sub, map_smul, Pi.sub_apply, Pi.smul_apply, smul_eq_mul] at e
  obtain ⟨a,b⟩ := abs_le.mp e
  obtain ⟨c,d⟩ := abs_le.mp (h u)
  rw [abs_le]
  constructor <;> linarith [le_abs_self (T (T r) u), neg_le_abs (T (T r) u)]

theorem sphericalSplit (φ : ℝ) :
    (1/2:ℝ)^2 + (√3/2)^2 * Real.cos φ = 1/4 + (3/4)*Real.cos φ := by
  rw [div_pow, div_pow, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
  ring

theorem uniformDirection {S : Type*} {r : S → ℝ} {M D L : ℝ}
    (sup : IsLUB (Set.range fun u => |r u|) M) (hd : 0 ≤ D)
    (meanSq : L ≤ (16/√567)*D) (a b : S → ℝ)
    (twice : ∀ u, |r u| ≤ 3*D + 4*|a u + b u|)
    (ends : ∀ u, |a u| ≤ M/64) (middle : ∀ u, |b u| ≤ (8/5)*L) :
    M ≤ 8*D := by
  have hs : M ≤ 3*D + 4*(M/64+(8/5)*L) := by
    apply sup.2
    rintro _ ⟨u,rfl⟩
    linarith [twice u, ends u, middle u, abs_add_le (a u) (b u)]
  have hc : 16/√567 ≤ (11/16:ℝ) := by
    rw [div_le_iff₀ (by positivity)]
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 567), Real.sqrt_nonneg 567]
  linarith [meanSq.trans (mul_le_mul_of_nonneg_right hc hd)]

theorem coordSum (x y z : ℝ) (unit : x^2+y^2+z^2 = 1) :
    |x|+|y|+|z| ≤ √3 := by
  apply Real.le_sqrt_of_sq_le
  nlinarith [sq_abs x, sq_abs y, sq_abs z, sq_nonneg (|x|-|y|),
    sq_nonneg (|y|-|z|), sq_nonneg (|z|-|x|)]

theorem bandResidual (D x y z a b c r : ℝ) (unit : x^2+y^2+z^2 = 1)
    (hr : |r| ≤ 8*D) (ha : |a| ≤ 8*D) (hb : |b| ≤ 8*D) (hc : |c| ≤ 8*D) :
    |r + x*a + y*b + z*c| ≤ 8*(1+√3)*D := by
  have hd : 0 ≤ 8*D := (abs_nonneg r).trans hr
  have h (u v : ℝ) (hv : |v| ≤ 8*D) : |u*v| ≤ |u| *(8*D) := by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left hv (abs_nonneg u)
  linarith [abs_add_le r (x*a), abs_add_le (r+x*a) (y*b),
    abs_add_le (r+x*a+y*b) (z*c), h x a ha, h y b hb, h z c hc,
    mul_le_mul_of_nonneg_right (coordSum x y z unit) hd]

theorem energyBand {I : Type*} {N D x y z : ℝ} (unit : x^2+y^2+z^2 = 1)
    (r a b c : I → ℝ)
    (normFormula : IsLUB (Set.range fun i => |r i+x*a i+y*b i+z*c i|) N)
    (res : ∀ i, |r i| ≤ 8*D) (sx : ∀ i, |a i| ≤ 8*D)
    (sy : ∀ i, |b i| ≤ 8*D) (sz : ∀ i, |c i| ≤ 8*D) :
    N ≤ 8*(1+√3)*D := by
  apply normFormula.2
  rintro _ ⟨i,rfl⟩
  exact bandResidual D x y z _ _ _ _ unit (res i) (sx i) (sy i) (sz i)

theorem pulseRemainder {D E t R : ℝ} (ht : 0 < |t|) (h : E*|t| < 1)
    (rem : |t| *D ≤ R + E*t^2*D) : D ≤ R/(|t| *(1-E*|t|)) := by
  rw [le_div_iff₀ (mul_pos ht (sub_pos.mpr h))]
  rw [← sq_abs t] at rem
  linarith

end LeanIV.Part5
end
