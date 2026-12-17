import LocalVI.Preparation

/-! The cofinal test with a single preparation and an integer diagonal penalty. -/
noncomputable section
namespace LocalVI.Joint
open LocalVI.Exterior LocalVI.Penalty LocalVI.Preparation Filter Submodule
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
variable (A : ℕ → StarSubalgebra ℂ (Op H)) (mono : Monotone A) (Ω : H)

def joined (h : Monotone A) : StarSubalgebra ℂ (Op H) where
  carrier := {a | ∃ j, a ∈ A j}
  mul_mem' := by
    rintro a b ⟨i, ha⟩ ⟨j, hb⟩
    exact ⟨max i j, mul_mem (h (le_max_left i j) ha) (h (le_max_right i j) hb)⟩
  add_mem' := by
    rintro a b ⟨i, ha⟩ ⟨j, hb⟩
    exact ⟨max i j, add_mem (h (le_max_left i j) ha) (h (le_max_right i j) hb)⟩
  star_mem' := by
    rintro a ⟨i, ha⟩
    exact ⟨i, star_mem ha⟩
  algebraMap_mem' := fun r => ⟨0, (A 0).algebraMap_mem r⟩

theorem vector_eventual (ξ : H) {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ j : ℕ in atTop, ∀ b : Op H, exterior (A j) b → ‖b‖ ≤ 1 →
      ‖b ξ‖^2 ≤ ‖missed (joined A mono) Ω ξ‖^2 + ε + j * ‖b Ω‖^2 := by
  let M := joined A mono
  have approx : ∃ a ∈ M, ‖ξ-a Ω‖^2 < ‖missed M Ω ξ‖^2 + ε/2 := by
    by_contra! h
    have hc : IsClosed {v : H | ‖missed M Ω ξ‖^2 + ε/2 ≤ ‖ξ-v‖^2} :=
      isClosed_le continuous_const (by fun_prop)
    have hi : (orbit M Ω : Set H) ⊆ {v : H | ‖missed M Ω ξ‖^2 + ε/2 ≤ ‖ξ-v‖^2} := by
      rintro _ ⟨a, ha, rfl⟩
      exact h _ ha
    have hu : ‖missed M Ω ξ‖^2 + ε/2 ≤ ‖ξ-(space M Ω).starProjection ξ‖^2 :=
      closure_minimal hi hc ((space M Ω).starProjection_apply_mem ξ)
    rw [missed, starProjection_orthogonal_val] at hu
    linarith
  obtain ⟨a, ⟨n,ha⟩, hdist⟩ := approx
  obtain ⟨t, _, ht⟩ := excess_upper (A n) Ω ξ a ha (half_pos hε)
  obtain ⟨k,hk⟩ := exists_nat_ge t
  filter_upwards [eventually_ge_atTop n, eventually_ge_atTop k] with j hj hjk
  intro b hb hn
  have hbe : exterior (A n) b := fun x hx => hb x (mono hj hx)
  have htj : t ≤ j := hk.trans (Nat.cast_le.mpr hjk)
  have hup := mul_le_mul_of_nonneg_right htj (sq_nonneg ‖b Ω‖)
  change ‖b ξ‖^2 ≤ ‖missed M Ω ξ‖^2 + ε + (j:ℝ) * ‖b Ω‖^2
  linarith only [ht b hbe hn, hup, hdist]

variable (p : Probe H)

theorem diagonal_eventual {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ j : ℕ in atTop, ∀ b : Op H, exterior (A j) b → ‖b‖ ≤ 1 →
      score p b - (j:ℝ) * ‖b Ω‖^2 ≤ score p (missed (joined A mono) Ω) + ε := by
  obtain ⟨n,hn⟩ := ((tendsto_order.mp p.mass.tendsto_sum_nat).1
    (1-ε/2) (by linarith)).exists
  let s := Finset.range n
  change 1-ε/2 < ∑ i ∈ s, p.w i at hn
  let q := missed (joined A mono) Ω
  have he : ∀ᶠ j : ℕ in atTop, ∀ i ∈ s, ∀ b : Op H, exterior (A j) b → ‖b‖ ≤ 1 →
      ‖b (p.ξ i)‖^2 ≤ ‖q (p.ξ i)‖^2 + ε/2 + (j:ℝ) * ‖b Ω‖^2 :=
    s.eventually_all.mpr fun i _ => vector_eventual A mono Ω (p.ξ i) (half_pos hε)
  filter_upwards [he] with j hj
  intro b hb hnorm
  have heach (i : ℕ) (his : i ∈ s) : weights p b i ≤
      weights p q i + p.w i * (ε/2 + (j:ℝ) * ‖b Ω‖^2) := by
    unfold weights
    rw [← mul_add, ← add_assoc]
    exact mul_le_mul_of_nonneg_left (hj i his b hb hnorm) (p.pos i).le
  have hsum := Finset.sum_le_sum heach
  rw [Finset.sum_add_distrib, ← Finset.sum_mul] at hsum
  have hmiss : ∑ i ∈ s, weights p q i ≤ score p q :=
    (summable_weights p (missed_contractive _ _)).sum_le_tsum s
      (fun i _ => weights_nonneg p _ i)
  have hw := p.mass.summable.sum_le_tsum s (fun i _ => (p.pos i).le)
  rw [p.mass.tsum_eq] at hw
  have hz : (∑ i ∈ s, p.w i)*(ε/2 + (j:ℝ) * ‖b Ω‖^2) ≤ ε/2 + (j:ℝ) * ‖b Ω‖^2 :=
    mul_le_of_le_one_left (by positivity) hw
  change score p b - (j:ℝ) * ‖b Ω‖^2 ≤ score p q + ε
  linarith only [hsum, hmiss, hz, hn, score_tail p hnorm s]

theorem diagonal_lower (j : ℕ) :
    ∃ b : Op H, exterior (A j) b ∧ ‖b‖ ≤ 1 ∧
    score p b - (j:ℝ) * ‖b Ω‖^2 = score p (missed (joined A mono) Ω) := by
  refine ⟨missed (joined A mono) Ω, ?_, missed_contractive _ _, ?_⟩
  · exact fun a ha => missed_exterior (joined A mono) Ω a ⟨j, ha⟩
  · simp [missed_vacuum]

theorem joint_cyclicity_iff (total : (span ℂ (Set.range p.ξ)).topologicalClosure = ⊤) :
    (∀ ε : ℝ, 0 < ε → ∀ᶠ j : ℕ in atTop, ∀ b : Op H, exterior (A j) b → ‖b‖ ≤ 1 →
      score p b - (j:ℝ) * ‖b Ω‖^2 ≤ ε) ↔ space (joined A mono) Ω = ⊤ := by
  rw [← faithful p (joined A mono) Ω total]
  constructor
  · intro h
    apply le_antisymm _ (tsum_nonneg (weights_nonneg p _))
    apply le_of_forall_pos_le_add
    intro ε hε
    obtain ⟨j, hj⟩ := (h ε hε).exists
    obtain ⟨b, hb, hn, he⟩ := diagonal_lower A mono Ω p j
    change score p (missed (joined A mono) Ω) ≤ 0 + ε
    rw [← he, zero_add]
    exact hj b hb hn
  · intro he ε hε
    simpa only [he, zero_add] using diagonal_eventual A mono Ω p hε

end LocalVI.Joint
