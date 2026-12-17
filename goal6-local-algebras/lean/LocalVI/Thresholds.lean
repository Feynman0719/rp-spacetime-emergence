import LocalVI.Counting
import Mathlib.Tactic.Positivity

/-! Integer thresholds, stability against a quadratic remainder, and the
two exact numbers of distinct witness strings. No assumption on the maximum
over all possible test lists is built into the witness cardinality. -/
noncomputable section
namespace LocalVI.Thresholds

/-- The linear coefficient is nonzero even for a sample exactly at the integer cutoff. -/
theorem stable_sign {δ R : ℝ} (hδ : 0 < δ) (hR : |δ * R| < 1)
    (l r : ℕ) :
    0 ≤ 2*δ*((l:ℝ)-r-1/2) + δ^2*R ↔ r < l := by
  obtain ⟨hb, ht⟩ := abs_lt.mp hR
  have h1 := mul_lt_mul_of_pos_left hb hδ
  have h2 := mul_lt_mul_of_pos_left ht hδ
  constructor
  · intro h
    by_contra! h'
    have hle := mul_le_mul_of_nonneg_left (Nat.cast_le.mpr h' : (l:ℝ) ≤ r) hδ.le
    nlinarith
  · intro h
    have ho : (r:ℝ) + 1 ≤ l := by
      exact_mod_cast Nat.succ_le_iff.mpr h
    have hle := mul_le_mul_of_nonneg_left ho hδ.le
    nlinarith

variable {m d : ℕ}

/-- The index j encodes threshold l=j+1, so a low threshold gives true for wedges. -/
def wedge (r : Fin d → Fin (m+1)) (i : Fin d) (j : Fin m) : Bool :=
  decide (j.val < (r i).val)

theorem wedge_injective :
    Function.Injective (@wedge m d) := by
  intro r s h
  funext i
  apply Fin.ext
  have he (j : Fin m) : j.val < (r i).val ↔ j.val < (s i).val := by
    have ht := congrFun (congrFun h i) j
    simpa [wedge] using ht
  rcases lt_trichotomy (r i).val (s i).val with hr|hr|hr
  · have hj := he ⟨(r i).val, by omega⟩
    simp only at hj
    omega
  · exact hr
  · have hj := he ⟨(s i).val, by omega⟩
    simp only at hj
    omega

/-- Two independent tips use the complemented bits. -/
def tips (r : Bool → Fin d → Fin (m+1)) (b : Bool) (i : Fin d) (j : Fin m) : Bool :=
  !(wedge (r b) i j)

theorem tips_injective :
    Function.Injective (@tips m d) := by
  intro r s h
  funext b
  apply wedge_injective
  funext i j
  simpa [tips] using congrFun (congrFun (congrFun h b) i) j

theorem wedge_witnesses (m d : ℕ) :
    Fintype.card (Set.range (@wedge m d)) = (m+1)^d := by
  rw [← Fintype.card_congr (Equiv.ofInjective _ wedge_injective)]
  simp

theorem tips_witnesses (m d : ℕ) :
    Fintype.card (Set.range (@tips m d)) = (m+1)^(2*d) := by
  rw [← Fintype.card_congr (Equiv.ofInjective _ tips_injective)]
  simp [pow_mul, Nat.mul_comm]

/-- If one system satisfied two such two-sided counting laws, their exponents
would agree. This uses an explicit violating sample size, without asymptotics. -/
theorem exponent_le (f : ℕ → ℕ) (a b k c : ℕ) (hk : 0 < k)
    (lower : ∀ n, (n / k + 1)^a ≤ f n)
    (upper : ∀ n, f n ≤ (c*n + c)^b) : a ≤ b := by
  by_contra! h
  let m := (c*k+c)^b + 1
  have hm : 0 < m := by unfold m; omega
  have hm' : (c*k+c)^b < m := Nat.lt_succ_self _
  have hl := (lower (m*k)).trans (upper (m*k))
  rw [Nat.mul_div_cancel _ hk] at hl
  have hge : c * (m*k) + c ≤ (c*k+c)*m := by
    rw [add_mul (c*k) c m]
    have h₁ : c ≤ c*m := by simpa using Nat.mul_le_mul_left c hm
    rw [show c*(m*k) = c*k*m by ac_rfl]
    exact Nat.add_le_add_left h₁ _
  have hh := hl.trans (Nat.pow_le_pow_left hge b)
  rw [mul_pow] at hh
  have hh' : m^(b+1) ≤ (m+1)^a := (Nat.pow_le_pow_left (Nat.le_succ m) _).trans
    (Nat.pow_le_pow_right (by omega) h)
  have ht := hh'.trans hh
  rw [pow_succ, Nat.mul_comm (m^b)] at ht
  exact (Nat.mul_lt_mul_of_pos_right hm' (pow_pos hm b)).not_ge ht

theorem exponent_unique (f : ℕ → ℕ) (a b k j c u : ℕ)
    (hk : 0 < k) (hj : 0 < j)
    (la : ∀ n, (n / k + 1)^a ≤ f n) (ua : ∀ n, f n ≤ (u*n + u)^a)
    (lb : ∀ n, (n / j + 1)^b ≤ f n) (ub : ∀ n, f n ≤ (c*n + c)^b) :
    a = b :=
  Nat.le_antisymm (exponent_le f a b k c hk la ub) (exponent_le f b a j u hj lb ua)

end LocalVI.Thresholds
