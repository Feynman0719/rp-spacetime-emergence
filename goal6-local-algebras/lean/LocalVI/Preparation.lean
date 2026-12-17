import LocalVI.Penalty
import Mathlib.Analysis.Normed.Group.InfiniteSum

/-! One preparation, countably many positive weights. The same penalty works
on the full infinite list up to any prescribed positive total error. -/
noncomputable section
namespace LocalVI.Preparation
open LocalVI.Exterior LocalVI.Penalty Filter Submodule
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

structure Probe (H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℂ H] where
  ξ : ℕ → H
  w : ℕ → ℝ
  unit : ∀ n, ‖ξ n‖ = 1
  pos : ∀ n, 0 < w n
  mass : HasSum w 1

variable (p : Probe H)
def weights (b : Op H) (i : ℕ) : ℝ := p.w i * ‖b (p.ξ i)‖^2
def score (b : Op H) := ∑' i, weights p b i
theorem weights_bound {b : Op H} (hb : ‖b‖ ≤ 1) (i : ℕ) :
    weights p b i ≤ p.w i := by
  have hu := b.le_opNorm (p.ξ i)
  rw [p.unit i, mul_one] at hu
  unfold weights
  exact mul_le_of_le_one_right (p.pos i).le
    (by simpa using pow_le_pow_left₀ (norm_nonneg _) (hu.trans hb) 2)

theorem weights_nonneg (b : Op H) (i : ℕ) : 0 ≤ weights p b i :=
  mul_nonneg (p.pos i).le (sq_nonneg _)

theorem summable_weights {b : Op H} (hb : ‖b‖ ≤ 1) :
    Summable (weights p b) :=
  Summable.of_nonneg_of_le (weights_nonneg p b) (weights_bound p hb) p.mass.summable

theorem score_tail {b : Op H} (hb : ‖b‖ ≤ 1) (s : Finset ℕ) :
    score p b ≤ ∑ i ∈ s, weights p b i + (1 - ∑ i ∈ s, p.w i) := by
  have bs := summable_weights p hb
  have ws := p.mass.summable
  have htail : (∑' i : ↥(↑s : Set ℕ)ᶜ, weights p b i) ≤
      ∑' i : ↥(↑s : Set ℕ)ᶜ, p.w i :=
    (bs.subtype _).tsum_le_tsum (fun i => weights_bound p hb i) (ws.subtype _)
  have hw := ws.sum_add_tsum_compl (s := s)
  rw [p.mass.tsum_eq] at hw
  unfold score
  rw [← bs.sum_add_tsum_compl (s := s)]
  exact add_le_add le_rfl (by linarith only [htail, hw])

variable [CompleteSpace H] (M : StarSubalgebra ℂ (Op H)) (Ω : H)

def costs : Set ℝ := {u | ∃ t : ℝ, 1 ≤ t ∧ ∀ b : Op H,
  exterior M b → ‖b‖ ≤ 1 → score p b - t*‖b Ω‖^2 ≤ u}

theorem uniform_penalty (s : Finset ℕ) {ε : ℝ} (hε : 0 < ε) :
    ∃ t : ℝ, 1 ≤ t ∧ ∀ b : Op H, exterior M b → ‖b‖ ≤ 1 →
    (∑ i ∈ s, weights p b i) ≤ score p (missed M Ω) + ε + t * ‖b Ω‖^2 := by
  have hi (i : ℕ) : ∀ᶠ t : ℝ in atTop, ∀ b : Op H, exterior M b → ‖b‖ ≤ 1 →
      ‖b (p.ξ i)‖^2 ≤ ‖missed M Ω (p.ξ i)‖^2 + ε + t * ‖b Ω‖^2 := by
    obtain ⟨u, ⟨t, _, ht⟩, _, hu⟩ :=
      (penalized_exact M Ω (p.ξ i)).exists_between (lt_add_of_pos_right _ hε)
    filter_upwards [eventually_ge_atTop t] with r hr
    intro b he hn
    have h := ht b he hn
    have hle := mul_le_mul_of_nonneg_right hr (sq_nonneg ‖b Ω‖)
    linarith
  have hall : ∀ᶠ t : ℝ in atTop, ∀ i ∈ s, ∀ b : Op H, exterior M b → ‖b‖ ≤ 1 →
      ‖b (p.ξ i)‖^2 ≤ ‖missed M Ω (p.ξ i)‖^2 + ε + t * ‖b Ω‖^2 :=
    (s.eventually_all).mpr fun i _ => hi i
  obtain ⟨t,ht,h⟩ := ((eventually_ge_atTop (1:ℝ)).and hall).exists
  refine ⟨t,ht,?_⟩
  intro b he hn
  have heach (i : ℕ) (his : i ∈ s) : weights p b i ≤
      weights p (missed M Ω) i + p.w i * (ε + t * ‖b Ω‖^2) := by
    unfold weights
    rw [← mul_add, ← add_assoc]
    exact mul_le_mul_of_nonneg_left (h i his b he hn) (p.pos i).le
  have hsum := Finset.sum_le_sum heach
  rw [Finset.sum_add_distrib, ← Finset.sum_mul] at hsum
  have hmiss : ∑ i ∈ s, weights p (missed M Ω) i ≤ score p (missed M Ω) :=
    (summable_weights p (missed_contractive M Ω)).sum_le_tsum s
      (fun i _ => weights_nonneg p _ i)
  have hw := p.mass.summable.sum_le_tsum s (fun i _ => (p.pos i).le)
  rw [p.mass.tsum_eq] at hw
  rw [add_assoc]
  exact hsum.trans (add_le_add hmiss (mul_le_of_le_one_left
    (add_nonneg hε.le (mul_nonneg (by linarith) (sq_nonneg _))) hw))

theorem mixture_exact :
    IsGLB (costs p M Ω) (score p (missed M Ω)) := by
  constructor
  · rintro u ⟨t, _, ht⟩
    simpa [missed_vacuum] using ht _ (missed_exterior M Ω) (missed_contractive M Ω)
  · intro u hu
    apply le_of_forall_pos_le_add
    intro ε hε
    obtain ⟨n,hn⟩ := ((tendsto_order.mp p.mass.tendsto_sum_nat).1
      (1-ε/2) (by linarith)).exists
    let s := Finset.range n
    change 1-ε/2 < ∑ i ∈ s, p.w i at hn
    obtain ⟨t,ht,h⟩ := uniform_penalty p M Ω s (half_pos hε)
    apply hu
    refine ⟨t,ht,?_⟩
    intro b he hb
    linarith only [score_tail p hb s, h b he hb, hn]

theorem faithful (total : (span ℂ (Set.range p.ξ)).topologicalClosure = ⊤) :
    score p (missed M Ω) = 0 ↔ space M Ω = ⊤ := by
  constructor
  · intro hz
    have hi (i : ℕ) : p.ξ i ∈ space M Ω := by
      have hu : weights p (missed M Ω) i ≤ score p (missed M Ω) :=
        (summable_weights p (missed_contractive M Ω)).le_tsum i
          (fun j _ => weights_nonneg p _ j)
      rw [hz] at hu
      have h := le_antisymm hu (weights_nonneg p _ i)
      unfold weights at h
      have ht := (mul_eq_zero.mp h).resolve_left (p.pos i).ne'
      have ha := norm_eq_zero.mp (sq_eq_zero_iff.mp ht)
      rw [missed, starProjection_orthogonal_val, sub_eq_zero] at ha
      exact starProjection_eq_self_iff.mp ha.symm
    have hspan : span ℂ (Set.range p.ξ) ≤ space M Ω := by
      apply span_le.mpr
      rintro _ ⟨i,rfl⟩
      exact hi i
    have h := topologicalClosure_minimal _ hspan (isClosed_topologicalClosure _)
    rw [total] at h
    exact top_unique h
  · intro h
    have hi (i : ℕ) : weights p (missed M Ω) i = 0 := by
      have hmem : p.ξ i ∈ space M Ω := by rw [h]; trivial
      rw [weights, missed, starProjection_orthogonal_val, starProjection_eq_self_iff.mpr hmem]
      simp
    simp [score, hi]

/-- A fixed total weighted list gives a criterion without a preselected local approximant. -/
theorem cyclicity_iff (total : (span ℂ (Set.range p.ξ)).topologicalClosure = ⊤) :
    (∀ ε : ℝ, 0 < ε → ∃ t : ℝ, 1 ≤ t ∧ ∀ b : Op H, exterior M b → ‖b‖ ≤ 1 →
      score p b - t * ‖b Ω‖^2 ≤ ε) ↔ space M Ω = ⊤ := by
  rw [← faithful p M Ω total]
  constructor
  · intro h
    have hn : 0 ≤ score p (missed M Ω) := tsum_nonneg (weights_nonneg p (missed M Ω))
    apply le_antisymm _ hn
    apply le_of_forall_pos_le_add
    intro ε hε
    rw [zero_add]
    exact (mixture_exact p M Ω).1 (h ε hε)
  · intro h ε hε
    obtain ⟨u, ⟨t,ht,hu⟩, _, hs⟩ :=
      (mixture_exact p M Ω).exists_between (show score p (missed M Ω) < ε by rwa [h])
    exact ⟨t, ht, fun b he hb => (hu b he hb).trans hs.le⟩

end LocalVI.Preparation
