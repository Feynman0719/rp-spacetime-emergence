import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Positivity

/-! The actual Banach nuclear norm and the orthogonal preparation lower bound.
The decompositions are countable, and the Hilbert space may be infinite dimensional. -/
noncomputable section
namespace LocalVI.Nuclear
open Finset Filter
open scoped Topology
variable {H X ι : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  [NormedAddCommGroup X] [NormedSpace ℂ X]

def prices (T : X →L[ℂ] H) : Set ℝ := {c | ∃ (f : ℕ → X →L[ℂ] ℂ) (v : ℕ → H),
  HasSum (fun k => ‖f k‖ * ‖v k‖) c ∧
  ∀ x, HasSum (fun k => f k x • v k) (T x)}

def index (T : X →L[ℂ] H) := sInf (prices T)

variable (s : Finset ι) (u : ι → H) (x : ι → X)

theorem bessel (hu : Orthonormal ℂ u) (v : H) :
    ∑ i ∈ s, ‖inner ℂ (u i) v‖ ≤ Real.sqrt s.card * ‖v‖ := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) (fun i => ‖inner ℂ (u i) v‖)
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at h
  have hb := h.trans (mul_le_mul_of_nonneg_left
    (hu.sum_inner_products_le v (s := s)) (by positivity))
  have h' := Real.le_sqrt_of_sq_le hb
  rwa [Real.sqrt_mul (by positivity), Real.sqrt_sq (norm_nonneg _)] at h'

theorem rank_one (hu : Orthonormal ℂ u) (hx : ∀ i ∈ s, ‖x i‖ ≤ 1)
    (f : X →L[ℂ] ℂ) (v : H) :
    ∑ i ∈ s, ‖inner ℂ (u i) (f (x i) • v)‖ ≤ Real.sqrt s.card * (‖f‖ * ‖v‖) := by
  calc
    _ ≤ ∑ i ∈ s, ‖f‖ * ‖inner ℂ (u i) v‖ := by
      refine sum_le_sum ?_
      intro i hi
      rw [inner_smul_right, norm_mul]
      apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
      exact (f.le_opNorm _).trans (mul_le_of_le_one_right (norm_nonneg _) (hx i hi))
    _ ≤ ‖f‖ * (Real.sqrt s.card * ‖v‖) := by
      rw [← Finset.mul_sum]
      exact mul_le_mul_of_nonneg_left (bessel s u hu v) (norm_nonneg _)
    _ = _ := mul_left_comm _ _ _

theorem finite_bound (hu : Orthonormal ℂ u) (hx : ∀ i ∈ s, ‖x i‖ ≤ 1)
    (f : ℕ → X →L[ℂ] ℂ) (v : ℕ → H) (r : Finset ℕ) :
    ∑ i ∈ s, ‖inner ℂ (u i) (∑ k ∈ r, f k (x i) • v k)‖ ≤
      Real.sqrt s.card * (∑ k ∈ r, ‖f k‖ * ‖v k‖) := by
  calc
    _ ≤ ∑ i ∈ s, ∑ k ∈ r, ‖inner ℂ (u i) (f k (x i) • v k)‖ := by
      refine sum_le_sum fun i _ => ?_
      rw [inner_sum]
      exact norm_sum_le _ _
    _ ≤ _ := by
      rw [Finset.sum_comm, Finset.mul_sum]
      exact sum_le_sum fun k _ => rank_one s u x hu hx (f k) (v k)

theorem price_bound (hu : Orthonormal ℂ u) (hx : ∀ i ∈ s, ‖x i‖ ≤ 1)
    (T : X →L[ℂ] H) {c : ℝ} (h : c ∈ prices T) :
    ∑ i ∈ s, ‖inner ℂ (u i) (T (x i))‖ ≤ Real.sqrt s.card * c := by
  obtain ⟨f,v,hp,hs⟩ := h
  have hi (i : ι) :
      Tendsto (fun n => ‖inner ℂ (u i) (∑ k ∈ range n, f k (x i) • v k)‖)
        atTop (𝓝 ‖inner ℂ (u i) (T (x i))‖) :=
    (tendsto_const_nhds.inner (hs (x i)).tendsto_sum_nat).norm
  exact le_of_tendsto_of_tendsto' (tendsto_finsetSum s fun i _ => hi i)
    (tendsto_const_nhds.mul hp.tendsto_sum_nat) (fun n => finite_bound s u x hu hx f v (range n))

theorem preparation_bound (hs : s.Nonempty)
    (hu : Orthonormal ℂ u) (hx : ∀ i ∈ s, ‖x i‖ ≤ 1)
    (T : X →L[ℂ] H) (nuclear : (prices T).Nonempty) :
    ∑ i ∈ s, ‖inner ℂ (u i) (T (x i))‖ ≤ Real.sqrt s.card * index T := by
  have hc : 0 < Real.sqrt s.card := Real.sqrt_pos.mpr
    (by exact_mod_cast Finset.card_pos.mpr hs)
  rw [← div_le_iff₀' hc]
  exact le_csInf nuclear fun _ h => (div_le_iff₀' hc).mpr (price_bound s u x hu hx T h)

end LocalVI.Nuclear
