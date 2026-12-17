import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Topology.Connected.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

namespace LetterVI.Rest

/-! The displaced boost estimate, propagation on a connected set,
subdivision of the boost and the two tip inequalities for a tilted wedge. -/

open Real Filter Set Topology

theorem tilt_size {c s q l : ℝ} (hc : 0 < c) (hq : |q| ≤ 1) (hl : 0 ≤ l)
    (hyper : c^2 - s^2 = 1) (norm : l^2 = c^2 - s^2*q^2) :
    1 ≤ l ∧ l ≤ c := by
  have a : q^2 ≤ 1 := by nlinarith [sq_abs q, abs_nonneg q]
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left a (sq_nonneg s)]
  · nlinarith [mul_nonneg (sq_nonneg s) (sq_nonneg q)]

theorem inward_margin {s R l a : ℝ} (hR : 0 ≤ R) (hl : l ≤ cosh s)
    (ha : R * exp |s| * cosh s < a) :
    R * l < a * exp (-|s|) := by
  rw [exp_neg, ← div_eq_mul_inv, lt_div_iff₀ (exp_pos _)]
  have h := mul_le_mul_of_nonneg_left hl (mul_nonneg hR (exp_pos |s|).le)
  linarith

section Travel
variable {G : Type*} [TopologicalSpace G]

/-- A local word chart supplies the reachability hypothesis. The directed
relation is taken in the direction of travel back to the chart center. -/
theorem orbit_closure (D O : Set G) (r : G → G → Prop)
    (step : ∀ ⦃x y⦄, r x y → x ∈ O → y ∈ O)
    (chart : ∀ x ∈ D, ∃ V ∈ 𝓝 x, ∀ y ∈ V, Relation.ReflTransGen r y x) :
    closure O ∩ D ⊆ O := by
  rintro x ⟨cl,xd⟩
  obtain ⟨V,hV,h⟩ := chart x xd
  obtain ⟨y,yV,yo⟩ := mem_closure_iff_nhds.mp cl V hV
  have lift : ∀ a b, Relation.ReflTransGen r a b → a ∈ O → b ∈ O := by
    intro a b chain
    induction chain with
    | refl => exact id
    | tail _ t ih => exact fun ha => step t (ih ha)
  exact lift y x (h y yV) yo

theorem whole_path {D O path : Set G} (opn : IsOpen O)
    (cl : closure O ∩ D ⊆ O) (conn : IsPreconnected path)
    (hd : path ⊆ D) (start : (path ∩ closure O).Nonempty) :
    path ⊆ O := by
  apply conn.subset_left_of_subset_union opn isClosed_closure.isOpen_compl
  · exact Set.disjoint_left.mpr (fun _ hx hn => hn (subset_closure hx))
  · intro x hx
    by_cases h : x ∈ closure O
    · exact Or.inl (cl ⟨h, hd hx⟩)
    · exact Or.inr h
  · obtain ⟨x,hx,h⟩ := start
    exact ⟨x,hx,cl ⟨h, hd hx⟩⟩

end Travel

theorem cosh_envelope {x : ℝ} (h : |x| ≤ 1) :
    1 ≤ cosh x ∧ cosh x ≤ exp (x^2) := by
  rw [cosh_eq]
  have h' : |-x| ≤ 1 := by simpa
  constructor
  · linarith [add_one_le_exp x, add_one_le_exp (-x)]
  · nlinarith [(abs_le.mp (abs_exp_sub_one_sub_id_le h)).2,
      (abs_le.mp (abs_exp_sub_one_sub_id_le h')).2, add_one_le_exp (x^2)]

theorem subdivision (r : ℝ) :
    Tendsto (fun n : ℕ => cosh (r/n)^n) atTop (𝓝 1) := by
  have small : ∀ᶠ n : ℕ in atTop, |r/(n:ℝ)| ≤ 1 := by
    have z := (tendsto_const_div_atTop_nhds_zero_nat r).abs
    simpa only [abs_zero] using (z.eventually (ge_mem_nhds (by simp : |(0:ℝ)| < 1)))
  have dlim : Tendsto (fun n : ℕ => exp (r^2/n)) atTop (𝓝 1) :=
    Real.tendsto_exp_nhds_zero_nhds_one.comp (tendsto_const_div_atTop_nhds_zero_nat _)
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds dlim
  · filter_upwards [small] with n hn
    exact one_le_pow₀ (cosh_envelope hn).1
  · filter_upwards [small, eventually_gt_atTop 0] with n hn hp
    have np : (n:ℝ) ≠ 0 := by exact_mod_cast hp.ne'
    have est := pow_le_pow_left₀ (cosh_pos _).le (cosh_envelope hn).2 n
    rw [← exp_nat_mul, show (n:ℝ) * (r/n)^2 = r^2/n by field_simp] at est
    exact est

theorem closed_radius {P : ℝ → Prop} (r R : ℝ)
    (upper : ∀ ⦃x y⦄, x ≤ y → P x → P y)
    (rc : ∀ x, (∀ y, x < y → P y) → P x)
    (split : ∀ n : ℕ, 0 < n → P (R * exp |r| * cosh (r/n)^n)) :
    P (R * exp |r|) := by
  have h : Tendsto (fun n : ℕ => R * exp |r| * cosh (r/n)^n)
      atTop (𝓝 (R * exp |r|)) := by
    simpa only [mul_one] using (subdivision r).const_mul (R * exp |r|)
  apply rc
  intro y hy
  obtain ⟨n,hn,hp⟩ := ((h.eventually (ge_mem_nhds hy)).and (eventually_gt_atTop 0)).exists
  exact upper hn (split n hp)

section Diamond

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

omit [NormedSpace ℝ E] in
theorem future_tip {ε L A B : ℝ} (he : 0 < ε) (hL : 1 ≤ L)
    (hA : |A-L| ≤ ε*L) (hB : |B-1/L| ≤ ε/L)
    {z : E} (hz : ‖z‖ ≤ ε) :
    A < (1+3*ε)*L ∧ (1-3*ε)/L < B ∧
    ‖z‖^2 < ((1+3*ε)*L-A) * (B-(1-3*ε)/L) := by
  have pos : 0 < L := by linarith
  have p : 0 < 2*ε*L := by positivity
  have q : 0 < 2*ε/L := by positivity
  have a : 2*ε*L ≤ (1+3*ε)*L-A := by linarith [(abs_le.mp hA).2]
  have b : 2*ε/L ≤ B-(1-3*ε)/L := by
    rw [sub_div, mul_div_assoc, mul_div_assoc]
    linarith [(abs_le.mp hB).1]
  refine ⟨by linarith,by linarith,?_⟩
  apply lt_of_lt_of_le _ (mul_le_mul a b q.le (p.le.trans a))
  rw [show 2*ε*L*(2*ε/L) = (2*ε)^2 by field_simp]
  exact sq_lt_sq' (by linarith [norm_nonneg z]) (by linarith)

theorem past_tip {ε L A B : ℝ} (he : 0 < ε) (hL : 1 ≤ L)
    (hA : |A-L| ≤ ε*L) (hB : |B-1/L| ≤ ε/L)
    {z v : E} (hz : ‖z‖ ≤ ε) (hc : 5*ε < 1-‖v‖) :
    3*ε*L < A ∧ B < (1-3*ε)/L+L ∧
    ‖z + L • v‖^2 < (A-3*ε*L) * ((1-3*ε)/L+L-B) := by
  have pos : 0 < L := by linarith
  have s : ‖z + L • v‖ < (1-4*ε)*L := by
    apply lt_of_le_of_lt (norm_add_le z (L • v))
    rw [norm_smul, Real.norm_of_nonneg pos.le]
    nlinarith [mul_lt_mul_of_pos_right hc pos, mul_le_mul_of_nonneg_left hL he.le]
  have p := lt_of_le_of_lt (norm_nonneg _) s
  have a : (1-4*ε)*L ≤ A-3*ε*L := by linarith [(abs_le.mp hA).1]
  have b : (1-4*ε)*L ≤ (1-3*ε)/L+L-B := by
    have d : ε/L ≤ ε*L := by
      rw [div_le_iff₀ pos]
      nlinarith [mul_le_mul_of_nonneg_left (show 1 ≤ L^2 by nlinarith) he.le]
    rw [sub_div, mul_div_assoc]
    linarith [(abs_le.mp hB).2]
  refine ⟨by linarith,by linarith,?_⟩
  apply lt_of_lt_of_le _ (mul_le_mul a b p.le (p.le.trans a))
  rw [← sq]
  exact sq_lt_sq' (by linarith [norm_nonneg (z+L • v)]) s

end Diamond
end LetterVI.Rest
