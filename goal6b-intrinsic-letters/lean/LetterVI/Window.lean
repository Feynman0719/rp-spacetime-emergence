import LetterVI.Axial
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.NoncommRing

namespace LetterVI.Window

/-! Projection dilation and the two short averages in a prescribed future. -/
open Matrix Filter Topology
open scoped InnerProductSpace
noncomputable section

section Corners
variable {A : Type*} [Ring A] [StarRing A]

def graph (a b : A) : Matrix (Fin 2) (Fin 2) A :=
  !![a,b;b,1-a]

theorem graph_projection (a b : A) (ha : star a = a) (hb : star b = b)
    (comm : a*b=b*a) (sq : b*b=a-a*a) :
    star (graph a b) = graph a b ∧ graph a b * graph a b = graph a b := by
  have h : graph a b = Axial.block (1-a) (1-a) b := by
    unfold graph Axial.block
    rw [sub_sub_cancel, hb]
  have s : star (1-a) = 1-a := by rw [star_sub, star_one, ha]
  have f : b*b = 1-a-(1-a)*(1-a) := by rw [sq]; noncomm_ring
  rw [h]
  refine ⟨Axial.self_adjoint _ _ _ s s, Axial.idempotent _ _ _ s s ?_ ?_ ?_⟩
  · rw [mul_sub, sub_mul, mul_one, one_mul, comm]
  · rw [hb, f]
  · rw [hb, f]

omit [StarRing A] in
theorem compression (a b : A) : graph a b 0 0 = a := rfl
end Corners

section Moments
variable {A : Type*} [Ring A] [Algebra ℝ A]

theorem moment_corners (a b z : A) (d : ℝ)
    (Y : Matrix (Fin 2) (Fin 2) A) (h : Y=!![a,d • b;d • b,z]) :
    (Y * Y) 0 0 = a*a + (d*d) • (b*b) ∧
    (Y * Y) 1 0 = d • (b*a+z*b) := by
  rw [h, Matrix.mul_fin_two]
  change a*a + (d • b)*(d • b) = _ ∧ (d • b)*a+z*(d • b) = _
  simp only [smul_mul_assoc, mul_smul_comm, smul_smul, smul_add, and_self]

theorem decode (a x : A) {d : ℝ} (hd : d ≠ 0) :
    (d*d)⁻¹ • ((a*a + (d*d) • x) - a*a) = x := by
  rw [add_sub_cancel_left, inv_smul_smul₀ (mul_ne_zero hd hd)]

theorem two_shifts {u v a b w : ℝ} (u₀ : 0 < u) (v₀ : 0 < v)
    (hu : u < a) (hv : v < b) (hw : a+b ≤ w) : 0 < u+v ∧ u+v < w :=
  ⟨add_pos u₀ v₀, lt_of_lt_of_le (add_lt_add hu hv) hw⟩
end Moments

section Weights
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
local notation "Op" => H →L[ℂ] H

theorem vacuum_bound (Ω e : H) (D : Op) (h : ‖D‖ ≤ 1) (u : ‖Ω‖ = 1)
    (v : ‖Ω-e‖ ≤ 1) (eq : ⟪Ω-e,D (Ω-e)⟫_ℂ = 0) :
    ‖⟪Ω,D Ω⟫_ℂ‖ ≤ 2*‖e‖ := by
  have t (ξ : H) : ‖D ξ‖ ≤ ‖ξ‖ := by
    simpa only [one_mul] using (D.le_of_opNorm_le h ξ)
  have r : ⟪Ω,D Ω⟫_ℂ = ⟪e,D Ω⟫_ℂ + ⟪Ω-e,D e⟫_ℂ := by
    rw [map_sub, inner_sub_right] at eq
    rw [← sub_eq_zero.mp eq, inner_sub_left]
    abel
  rw [r]
  calc
    _ ≤ ‖⟪e,D Ω⟫_ℂ‖ + ‖⟪Ω-e,D e⟫_ℂ‖ := norm_add_le _ _
    _ ≤ ‖e‖ * 1 + 1 * ‖e‖ := by
      apply add_le_add
      · exact (norm_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left
          ((t Ω).trans_eq u) (norm_nonneg _))
      · exact (norm_inner_le_norm _ _).trans
          (mul_le_mul v (t e) (norm_nonneg _) zero_le_one)
    _ = 2*‖e‖ := by ring

theorem exact_weight {c r : ℝ} (hr : 0 ≤ r) {g : ℝ → ℝ}
    (cont : ContinuousOn g (Set.Icc (-3*r) (3*r)))
    (err : ∀ s ∈ Set.Icc (-3*r) (3*r), |g s - c - s| ≤ 2*r) :
    ∃ s ∈ Set.Icc (-3*r) (3*r), g s = c := by
  have order : -3*r ≤ 3*r := by linarith
  apply intermediate_value_Icc order cont
  have l := (abs_le.mp (err _ (Set.left_mem_Icc.mpr order))).2
  have u := (abs_le.mp (err _ (Set.right_mem_Icc.mpr order))).1
  constructor <;> linarith

theorem vacuum_strong (Ω : H) (X : ℕ → Op) (C : Set (Op))
    (dense : Dense (Set.range fun s : C => s.val Ω))
    (comm : ∀ n, ∀ s ∈ C, X n * s = s * X n)
    (bound : ∀ n, ‖X n‖ ≤ 1) (null : Tendsto (fun n => X n Ω) atTop (𝓝 0)) (ξ : H) :
    Tendsto (fun n => X n ξ) atTop (𝓝 0) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨_,h,⟨s,rfl⟩⟩ := Metric.dense_iff.mp dense ξ (ε/2) (half_pos hε)
  have t : Tendsto (fun n => X n (s.val Ω)) atTop (𝓝 0) := by
    have t' := (s.val.continuous.tendsto _).comp null
    have a (n : ℕ) : X n (s.val Ω) = s.val (X n Ω) := DFunLike.congr_fun (comm n s s.property) Ω
    simpa only [Function.comp_def, map_zero, ← a] using t'
  filter_upwards [Metric.tendsto_nhds.mp t (ε/2) (half_pos hε)] with n hn
  calc
    _ ≤ dist (X n ξ) (X n (s.val Ω)) + dist (X n (s.val Ω)) 0 := dist_triangle _ _ _
    _ < ε/2 + ε/2 := by
      apply add_lt_add _ hn
      rw [dist_eq_norm, ← map_sub]
      apply lt_of_le_of_lt ((X n).le_of_opNorm_le (bound n) _)
      change dist (s.val Ω) ξ < ε / 2 at h
      rw [dist_comm] at h
      simpa only [one_mul, dist_eq_norm] using h
    _ = ε := add_halves _

theorem strong_square {Z : ℕ → Op} {Y : Op} (b : ∀ n, ‖Z n‖ ≤ 1)
    (h : ∀ v, Tendsto (fun n => Z n v) atTop (𝓝 (Y v))) (ξ : H) :
    Tendsto (fun n => Z n (Z n ξ)) atTop (𝓝 (Y (Y ξ))) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  filter_upwards [Metric.tendsto_nhds.mp (h ξ) (ε/2) (half_pos hε),
    Metric.tendsto_nhds.mp (h (Y ξ)) (ε/2) (half_pos hε)] with n hn hm
  calc
    _ ≤ dist (Z n (Z n ξ)) (Z n (Y ξ)) + dist (Z n (Y ξ)) (Y (Y ξ)) := dist_triangle _ _ _
    _ < ε/2 + ε/2 := by
      apply add_lt_add _ hm
      rw [dist_eq_norm, ← map_sub]
      apply lt_of_le_of_lt ((Z n).le_of_opNorm_le (b n) _)
      simpa only [one_mul, dist_eq_norm] using hn
    _ = ε := add_halves _

theorem read_limit {Z S : ℕ → Op} {Y X : Op} {d : ℝ} (hd : d ≠ 0)
    (b : ∀ n, ‖Z n‖ ≤ 1) (z : ∀ v, Tendsto (fun n => Z n v) atTop (𝓝 (Y v)))
    (s : ∀ v, Tendsto (fun n => S n v) atTop (𝓝 (Y (Y v) + (d*d) • X v))) (ξ : H) :
    Tendsto (fun n => (d*d)⁻¹ • (S n ξ - Z n (Z n ξ))) atTop (𝓝 (X ξ)) := by
  have h := ((s ξ).sub (strong_square b z ξ)).const_smul ((d*d)⁻¹)
  simpa only [add_sub_cancel_left, inv_smul_smul₀ (mul_ne_zero hd hd)] using h

end Weights

section Cost
variable {ι H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
local notation "Op" => H →L[ℂ] H

def word (B : ι → Op) (Ω : H) : List ι → H
  | [] => Ω
  | i :: tail => B i (word B Ω tail)

theorem two_states (C : Op) (Ω : H) (hc : ∀ v, C (C v) = v) (l : List ι) :
    word (fun _ => C) Ω l = Ω ∨ word (fun _ => C) Ω l = C Ω := by
  induction l with
  | nil => exact Or.inl rfl
  | cons i l ih =>
    rw [word]
    rcases ih with h|h
    · exact Or.inr (congrArg C h)
    · exact Or.inl (by rw [h, hc])

theorem reflection_error (B C : Op) (Ω : H)
    (hb : ∀ v, B (B v) = v) (hc : ∀ v, C (C v) = v)
    (hu : ∀ v, ‖B v‖ = ‖v‖) :
    ‖B (C Ω) - C (C Ω)‖ = ‖B Ω - C Ω‖ := by
  rw [hc, ← hu (B (C Ω) - Ω), map_sub, hb, norm_sub_rev]

theorem word_modulus (B : ι → Op) (C : Op) (Ω : H)
    (hb : ∀ i v, B i (B i v) = v) (hc : ∀ v, C (C v) = v)
    (hu : ∀ i v, ‖B i v‖ = ‖v‖) (δ : ℝ) (bound : ∀ i, ‖B i Ω - C Ω‖ ≤ δ)
    (l : List ι) :
    ‖word B Ω l - word (fun _ => C) Ω l‖ ≤ l.length * δ := by
  induction l with
  | nil => simp [word]
  | cons i l ih =>
    rw [word, word, List.length_cons, Nat.cast_add, Nat.cast_one, add_mul, one_mul]
    let v := word (fun _ : ι => C) Ω l
    have tr := dist_triangle (B i (word B Ω l)) (B i v) (C v)
    simp only [dist_eq_norm] at tr
    apply tr.trans
    apply add_le_add
    · rwa [← map_sub, hu]
    · change ‖B i v - C v‖ ≤ δ
      dsimp [v]
      rcases two_states C Ω hc l with h|h
      · rw [h]; exact bound i
      · rw [h, reflection_error (B i) C Ω (hb i) hc (hu i)]
        exact bound i

theorem cost {J : Type*} (s : Finset J) (x y : J → H) (a : J → ℂ)
    (ξ : H) (unit : ‖ξ‖ = 1) (l : J → ℕ) (δ ε : ℝ)
    (bound : ∀ j, ‖x j - y j‖ ≤ (l j:ℝ)*δ)
    (orth : ∀ j, ⟪ξ, y j⟫_ℂ = 0)
    (err : ‖(∑ j ∈ s, a j • x j) - ξ‖ ≤ ε) :
    1-ε ≤ δ*(∑ j ∈ s, ‖a j‖ * (l j:ℝ)) := by
  let X := ∑ j ∈ s, a j • x j
  let Y := ∑ j ∈ s, a j • y j
  have hY : ⟪ξ, Y⟫_ℂ = 0 := by simp [Y, inner_sum, inner_smul_right, orth]
  have low : 1 ≤ ‖ξ - Y‖ := by
    have c : ‖⟪ξ, ξ-Y⟫_ℂ‖ ≤ ‖ξ‖*‖ξ-Y‖ := norm_inner_le_norm _ _
    simpa [inner_sub_right, hY, inner_self_eq_norm_sq_to_K, unit] using c
  have h : 1 - ε ≤ ‖X-Y‖ := by
    have tr := dist_triangle ξ X Y
    simp only [dist_eq_norm] at tr
    have u := low.trans tr
    rw [norm_sub_rev ξ X] at u
    change ‖X-ξ‖ ≤ ε at err
    linarith only [u, err]
  apply h.trans
  dsimp [X,Y]
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro j _
  rw [← smul_sub, norm_smul]
  exact (mul_le_mul_of_nonneg_left (bound j) (norm_nonneg (a j))).trans_eq (by ring)

end Cost
end
end LetterVI.Window
