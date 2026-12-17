import LocalVI.Exterior

/-! A uniform gap on the missed probability in finite multiplicity.
The nonzero idempotent bound even holds without self-adjointness. -/
noncomputable section
namespace LocalVI.Shell
open Finset
variable {ι : Type*} [Fintype ι]

def mass (D : ι → ι → ℂ) := ∑ i, ∑ j, ‖D i j‖^2

theorem gap (D : ι → ι → ℂ) (proj : ∀ i k, ∑ j, D i j * D j k = D i k)
    (hne : D ≠ 0) : 1 ≤ mass D := by
  have hex : ∃ i k, D i k ≠ 0 := by
    by_contra! h
    exact hne (by funext i k; exact h i k)
  obtain ⟨i₀,k,hk⟩ := hex
  let c := ∑ j, ‖D j k‖^2
  have hc : 0 < c := sum_pos' (fun _ _ => sq_nonneg _)
    ⟨i₀, mem_univ _, sq_pos_of_pos (norm_pos_iff.mpr hk)⟩
  have hx (i : ι) : ‖D i k‖^2 ≤ (∑ j, ‖D i j‖^2)*c := by
    have hu : ‖D i k‖ ≤ ∑ j, ‖D i j‖*‖D j k‖ := by
      rw [← proj i k]
      simpa only [norm_mul] using norm_sum_le univ (fun j => D i j * D j k)
    exact (pow_le_pow_left₀ (norm_nonneg _) hu 2).trans
      (sum_mul_sq_le_sq_mul_sq univ (fun j => ‖D i j‖) (fun j => ‖D j k‖))
  have ht : c ≤ mass D * c := by
    rw [mass, Finset.sum_mul]
    exact sum_le_sum fun i _ => hx i
  exact le_of_mul_le_mul_right (by simpa using ht : 1*c ≤ mass D*c) hc

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
variable (u : ι → H)

theorem packet_norm (hu : Orthonormal ℂ u) (c : ι → ℂ) :
    ‖∑ i, c i • u i‖^2 = ∑ i, ‖c i‖^2 := by
  classical
  have he (x : H) : inner ℂ x x = (↑‖x‖ : ℂ)^2 := inner_self_eq_norm_sq_to_K x
  apply Complex.ofReal_injective
  rw [Complex.ofReal_pow, ← he, sum_inner, Complex.ofReal_sum]
  apply sum_congr rfl
  intro i _
  rw [inner_sum]
  rw [sum_eq_single i]
  · rw [inner_smul_left, inner_smul_right, orthonormal_iff_ite.mp hu, ite_eq_left rfl,
      mul_one, mul_comm, Complex.mul_conj, Complex.normSq_eq_norm_sq]
  · intro j _ hji
    rw [inner_smul_left, inner_smul_right, orthonormal_iff_ite.mp hu, ite_eq_right hji.symm,
      mul_zero, mul_zero]
  · simp

theorem finite_probe [Nonempty ι] (hu : Orthonormal ℂ u)
    (D : ι → ι → ℂ) (proj : ∀ i k, ∑ j, D i j * D j k = D i k)
    (small : (∑ i, ‖∑ j, D i j • u j‖^2) / (Fintype.card ι : ℝ) <
      1/(Fintype.card ι : ℝ)) : D = 0 := by
  have hc : 0 < (Fintype.card ι : ℝ) := by exact_mod_cast Fintype.card_pos
  have ht := (div_lt_div_iff_of_pos_right hc).mp small
  have hm : (∑ i, ‖∑ j, D i j • u j‖^2) = mass D :=
    sum_congr rfl fun i _ => packet_norm u hu (D i)
  rw [hm] at ht
  exact by_contra fun hn => (gap D proj hn).not_gt ht

end LocalVI.Shell
