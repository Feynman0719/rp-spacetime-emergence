import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

/-! The finite algebra behind the sign-pattern upper bound.
For a polynomial with isolated leading pure powers in its gradient, evaluate
monomials on any finite set of critical points. -/
noncomputable section
namespace LocalVI.Counting
open Finset Submodule
variable {α ι : Type*} [Fintype ι] (x : α → ι → ℝ)

def mon (m : ι → ℕ) : α → ℝ := fun a => ∏ i, (x a i) ^ (m i)
def bounded (k : ℕ) : Submodule ℝ (α → ℝ) :=
  span ℝ (Set.range fun b : ι → Fin k => mon x (fun i => (b i).val))

theorem mon_add (m n : ι → ℕ) :
    mon x (m+n) = mon x m * mon x n := by
  funext a
  simp only [mon, Pi.add_apply, pow_add, prod_mul_distrib, Pi.mul_apply]

theorem mon_coord [DecidableEq ι] (i : ι) (r : ℕ) :
    mon x (fun j => if i = j then r else 0) = fun a => x a i ^ r := by
  funext a
  simp [mon]

/-- Lower powers in the gradient. The term sets need not be disjoint. -/
def Relations (k : ℕ) : Prop :=
  ∀ i : ι, ∃ (s : Finset (ι → ℕ)) (c : (ι → ℕ) → ℝ),
    (∀ m ∈ s, (∑ j, m j) < k) ∧
    (fun a => x a i ^ k) = ∑ m ∈ s, c m • mon x m

theorem reduce {k : ℕ} (h : Relations x k) (m : ι → ℕ) :
    mon x m ∈ bounded x k := by
  classical
  generalize he : ∑ j, m j = t
  induction t using Nat.strong_induction_on generalizing m with
  | ind t ih =>
    by_cases hsmall : ∀ j, m j < k
    · exact subset_span (Set.mem_range.mpr ⟨fun j => ⟨m j, hsmall j⟩, rfl⟩)
    push Not at hsmall
    obtain ⟨i,hi⟩ := hsmall
    let d : ι → ℕ := fun j => if i=j then k else 0
    let r := m - d
    have hd : ∑ j, d j = k := by simp [d]
    have hdec : m = r + d := by
      funext j
      change m j = m j - d j + d j
      apply (Nat.sub_add_cancel _).symm
      by_cases hj : i=j
      · subst j
        simpa [d]
      · simp [d,hj]
    have ht : (∑ j, r j) + k = t := by
      calc
        _ = (∑ j, r j) + (∑ j, d j) := by rw [hd]
        _ = ∑ j, (r+d) j := by simp [sum_add_distrib]
        _ = t := by rw [← hdec, he]
    obtain ⟨s,c,hs,hc⟩ := h i
    have hd' : mon x d = (fun a => x a i ^ k) := mon_coord x i k
    rw [hdec, mon_add, hd', hc, Finset.mul_sum]
    apply Submodule.sum_mem
    intro b hb
    rw [mul_smul_comm, ← mon_add]
    apply Submodule.smul_mem
    apply ih (∑ j, (r+b) j) _ (r+b) rfl
    simp only [Pi.add_apply, sum_add_distrib]
    exact ht ▸ Nat.add_lt_add_left (hs b hb) _

theorem full_span [Fintype α] (inj : Function.Injective x)
    {k : ℕ} (h : Relations x k) : bounded x k = ⊤ := by
  classical
  let B := bounded x k
  have h1 : (1 : α → ℝ) ∈ B := by
    have hm : mon x (fun _ => 0) = 1 := by funext a; simp [mon]
    rw [← hm]
    exact reduce x h _
  have hmul (i : ι) (v : α → ℝ) (hv : v ∈ B) : (fun a => x a i) * v ∈ B := by
    induction hv using Submodule.span_induction with
    | mem w hw =>
      obtain ⟨b, rfl⟩ := hw
      have hi : (fun a => x a i) = mon x (fun j => if i=j then 1 else 0) := by
        rw [mon_coord]
        simp
      rw [hi, ← mon_add]
      exact reduce x h _
    | zero => rw [mul_zero]; exact B.zero_mem
    | add u v _ _ hu hv => rw [mul_add]; exact B.add_mem hu hv
    | smul c v _ hv => rw [mul_smul_comm]; exact B.smul_mem c hv
  have hdelta (a : α) : (fun b : α => if a = b then (1:ℝ) else 0) ∈ B := by
    let S := univ.erase a
    have sep (b : ↥S) : ∃ i, x a i ≠ x b.val i := by
      by_contra! h'
      exact (mem_erase.mp b.property).1 (inj (funext h')).symm
    choose i hi using sep
    let f (b : ↥S) (w : α) := (x a (i b) - x b.val (i b))⁻¹ *
      (x w (i b) - x b.val (i b))
    have mulf (b : ↥S) (v : α → ℝ) (hv : v ∈ B) : f b * v ∈ B := by
      have he : f b * v = (x a (i b) - x b.val (i b))⁻¹ •
          ((fun t => x t (i b)) * v - x b.val (i b) • v) := by
        funext w
        simp only [Pi.mul_apply, f, Pi.smul_apply, Pi.sub_apply, smul_eq_mul, mul_assoc, sub_mul]
      rw [he]
      exact B.smul_mem _ (B.sub_mem (hmul _ _ hv) (B.smul_mem _ hv))
    have hp (s : Finset ↥S) : ∏ b ∈ s, f b ∈ B := by
      induction s using Finset.induction_on with
      | empty => simpa using h1
      | @insert b t hb ih =>
        rw [prod_insert hb]
        exact mulf b _ ih
    have he : (fun b : α => if a=b then (1:ℝ) else 0) = ∏ b : ↥S, f b := by
      funext w
      rw [Finset.prod_apply]
      by_cases heq : a=w
      · subst w
        rw [ite_eq_left rfl]
        symm
        apply prod_eq_one
        intro b _
        exact inv_mul_cancel₀ (sub_ne_zero.mpr (hi b))
      · rw [ite_eq_right heq]
        symm
        exact prod_eq_zero (mem_univ (⟨w,mem_erase.mpr ⟨Ne.symm heq,mem_univ w⟩⟩ : ↥S))
          (by simp [f])
    rw [he]
    exact hp _
  apply Submodule.eq_top_iff'.mpr
  intro v
  have he : v = ∑ a : α, v a • (fun b : α => if a=b then (1:ℝ) else 0) := by
    funext b
    simp
  rw [he]
  exact B.sum_mem (fun a _ => B.smul_mem _ (hdelta a))

/-- Bound the number of distinct real solutions to the reduced equations. -/
theorem solution_count [Fintype α] (inj : Function.Injective x)
    {k : ℕ} (h : Relations x k) : Fintype.card α ≤ k ^ Fintype.card ι := by
  classical
  let f := fun b : ι → Fin k => mon x (fun i => (b i).val)
  have hu : span ℝ (Set.range f) = ⊤ := full_span x inj h
  have hb := finrank_span_le_card (R := ℝ) (Set.range f)
  rw [hu, finrank_top, Module.finrank_pi, Set.toFinset_card] at hb
  exact hb.trans (by simpa [Fintype.card_fun] using Fintype.card_range_le f)

end LocalVI.Counting
