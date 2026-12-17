import LetterVI.Depth
import LetterVI.Perturbation
import Mathlib.Analysis.InnerProductSpace.Projection.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing

namespace LetterVI.Hierarchy

/-! Lie blocks with additive slot counts. Use the product of two operator rings
for R, with q the difference of the two expectations. The negative-frequency
separation used to pass from a whole commutator orbit to one product is an
explicit hypothesis of the abstract induction. -/

section Product

variable {R I : Type*} [Ring R]

def comm (x y : R) := x*y-y*x

theorem adjacent (x y z : R) :
    comm x (comm y z) - comm y (comm x z) = comm (comm x y) z := by
  unfold comm
  noncomm_ring

theorem rule (x y z : R) : comm x (y*z) = comm x y*z + y*comm x z := by
  unfold comm
  noncomm_ring

def word (A : I → R) (l : List I) := (l.map A).prod
def cost (w : I → ℕ) (l : List I) := (l.map w).sum

theorem bracket_step (A : I → R) (w : I → ℕ) (b : I → I → I)
    (hb : ∀ x y, A (b x y) = comm (A x) (A y))
    (hw : ∀ x y, w (b x y) = w x + w y)
    (q : R →+ ℂ) (z : I) (l : List I) (p : R)
    (lower : ∀ u : List I, u.length = l.length → cost w u = w z + cost w l →
      q (p * word A u) = 0) : q (p * comm (A z) (word A l)) = 0 := by
  induction l generalizing p with
  | nil => simp [comm, word]
  | cons a l ih =>
    have e := lower (b z a :: l) rfl (by simp [cost, hw, add_assoc])
    have f : q (p * (comm (A z) (A a) * word A l)) = 0 := by
      simpa only [word, List.map_cons, List.prod_cons, hb] using e
    have g : q (p * A a * comm (A z) (word A l)) = 0 := by
      apply ih
      intro u hu hw'
      rw [mul_assoc]
      apply lower (a :: u) (by simp [hu])
      simp only [cost, List.map_cons, List.sum_cons] at hw' ⊢
      omega
    change q (p * comm (A z) (A a * word A l)) = 0
    rw [rule, mul_add, map_add, f, zero_add, ← mul_assoc, g]

theorem from_response (A : I → R) (w : I → ℕ) (b : I → I → I) (T : ℝ → I → I)
    (hb : ∀ x y, A (b x y) = comm (A x) (A y))
    (hw : ∀ x y, w (b x y) = w x + w y)
    (ht : ∀ t x, w (T t x) = w x)
    (q : R →+ ℂ) (hq : q 1 = 0) (N : ℕ)
    (blocks : ∀ x, w x ≤ N → q (A x) = 0)
    (separate : ∀ (x : I) (y : R), q (A x) = 0 → q y = 0 →
      (∀ t, q (comm (A (T t x)) y) = 0) → q (A x * y) = 0)
    (l : List I) (bound : cost w l ≤ N) : q (word A l) = 0 := by
  suffices s : ∀ n : ℕ, ∀ u : List I, u.length ≤ n → cost w u ≤ N → q (word A u) = 0 from
    s l.length l le_rfl bound
  intro n
  induction n with
  | zero =>
    intro u hu _
    have e : u = [] := List.length_eq_zero_iff.mp (by omega)
    simp [e, word, hq]
  | succ n ih =>
    intro u hu hc
    cases u with
    | nil => simp [word, hq]
    | cons a r =>
      change w a + cost w r ≤ N at hc
      have hr : r.length ≤ n := by simp only [List.length_cons] at hu; omega
      change q (A a * word A r) = 0
      apply separate a _ (blocks a (by omega)) (ih r hr (by omega))
      intro t
      have e := bracket_step A w b hb hw q (T t a) r 1 (by
        intro v hv he
        rw [one_mul]
        exact ih v (hv ▸ hr) (by rw [he,ht]; exact hc))
      rwa [one_mul] at e

end Product

section Cyclic

open LetterVI.Depth Submodule
variable {H I : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
noncomputable section

def layer (X : I → H →L[ℂ] H) (Ω : H) (k : ℕ) :=
  (span ℂ (Set.range (columns X Ω k))).topologicalClosure

theorem short_mem (X : I → H →L[ℂ] H) (Ω : H) (k : ℕ)
    (l : List I) (len : l.length ≤ k) : run X l Ω ∈ layer X Ω k :=
  le_topologicalClosure _ (subset_span (R := ℂ)
    (show run X l Ω ∈ Set.range (columns X Ω k) from ⟨⟨l,len⟩,rfl⟩))

theorem next_layer (X : I → H →L[ℂ] H) (Ω : H) (k : ℕ)
    (i : I) (v : H) (hv : v ∈ layer X Ω k) : X i v ∈ layer X Ω (k+1) := by
  let C := (layer X Ω (k+1)).comap (X i).toLinearMap
  have h : span ℂ (Set.range (columns X Ω k)) ≤ C := by
    apply span_le.mpr
    rintro _ ⟨⟨l,hl⟩,rfl⟩
    exact short_mem X Ω (k+1) (i::l) (by simpa)
  have closed : IsClosed (C : Set H) :=
    (isClosed_topologicalClosure _).preimage (X i).continuous
  exact topologicalClosure_minimal _ h closed hv

theorem halt_iff (X : I → H →L[ℂ] H) (Ω : H) (k : ℕ) :
    layer X Ω (k+1) ≤ layer X Ω k ↔ ∀ l, run X l Ω ∈ layer X Ω k := by
  constructor
  · intro h l
    induction l with
    | nil => exact short_mem X Ω k [] (Nat.zero_le k)
    | cons i l ih => exact h (next_layer X Ω k i _ ih)
  · intro h
    apply topologicalClosure_minimal
    · apply span_le.mpr
      rintro _ ⟨l,rfl⟩
      exact h l.val
    · exact isClosed_topologicalClosure _

theorem leakage (K : Submodule ℂ H) [K.HasOrthogonalProjection]
    (U : H ≃ₗᵢ[ℂ] H) (v : H) :
    ‖U v - K.starProjection (U v)‖^2 = ‖v‖^2 - ‖K.starProjection (U v)‖^2 := by
  have e := K.norm_sq_eq_add_norm_sq_starProjection (U v)
  rw [Submodule.starProjection_orthogonal_val, U.norm_map] at e
  linarith only [e]

theorem compression_detects (K : Submodule ℂ H) [K.HasOrthogonalProjection]
    (U : H ≃ₗᵢ[ℂ] H) (v : H) :
    ‖K.starProjection (U v)‖ = ‖v‖ ↔ U v ∈ K := by
  rw [K.mem_iff_norm_starProjection (U v), U.norm_map]

end
end Cyclic
section Compressed

variable {R : Type*} [NormedRing R] [NormOneClass R]

def reduced (P : R) : List R → R
  | [] => P
  | a :: l => P*a*reduced P l

omit [NormOneClass R] in
theorem norm_pair {A B : R} (ha : ‖A‖ ≤ 1) (hb : ‖B‖ ≤ 1) :
    ‖A*B‖ ≤ 1 :=
  (norm_mul_le _ _).trans ((mul_le_of_le_one_left (norm_nonneg _) ha).trans hb)

theorem compressed_word_error (P Q : R) (pp : P*P = P) (qq : Q*Q = Q)
    (qp : Q*P = 0) (sum : P+Q = 1) (hp : ‖P‖ ≤ 1) (hq : ‖Q‖ ≤ 1)
    (δ : ℝ) (l : List R)
    (data : ∀ A ∈ l, ‖A‖ ≤ 1 ∧ ‖P*A*Q‖ ≤ δ ∧ ‖Q*A*P‖ ≤ δ) :
    ‖Q*(l.prod*P)‖ ≤ l.length*δ ∧
    ‖P*(l.prod*P)-reduced P l‖ ≤ l.length*((l.length : ℝ)-1)*δ^2/2 := by
  induction l with
  | nil => simp [reduced, pp, qp]
  | cons a t ih =>
    obtain ⟨ha,hpq,hqp⟩ := data a List.mem_cons_self
    have dt := fun x hx => data x (List.mem_cons_of_mem a hx)
    obtain ⟨out,err⟩ := ih dt
    have b : ‖t.prod*P‖ ≤ 1 :=
      norm_pair (Perturbation.product_bound t fun x hx => (dt x hx).1) hp
    have h1 : Q*((a*t.prod)*P) =
        Q*a*P*(t.prod*P) + Q*a*(Q*(t.prod*P)) := by
      rw [← mul_assoc (Q*a) Q, ← add_mul, ← mul_add, sum, mul_one, mul_assoc, mul_assoc]
    have h2 : P*((a*t.prod)*P) - P*a*reduced P t =
        P*a*(P*(t.prod*P) - reduced P t) + P*a*Q*(Q*(t.prod*P)) := by
      rw [mul_sub, ← mul_assoc (P*a*Q) Q, mul_assoc (P*a) Q, qq, ← mul_assoc (P*a) P,
        sub_add_eq_add_sub, ← add_mul, ← mul_add, sum, mul_one, mul_assoc, mul_assoc, mul_assoc]
    rw [List.prod_cons, List.length_cons, reduced, h1, h2]
    push_cast
    constructor
    · apply (norm_add_le _ _).trans
      apply (add_le_add ((norm_mul_le _ _).trans
        ((mul_le_of_le_one_right (norm_nonneg _) b).trans hqp))
        ((norm_mul_le _ _).trans
        ((mul_le_of_le_one_left (norm_nonneg _) (norm_pair hq ha)).trans out))).trans
      exact le_of_eq (by ring)
    · apply (norm_add_le _ _).trans
      apply (add_le_add ((norm_mul_le _ _).trans
        ((mul_le_of_le_one_left (norm_nonneg _) (norm_pair hp ha)).trans err))
        ((norm_mul_le _ _).trans (mul_le_mul hpq out (norm_nonneg _) ((norm_nonneg _).trans hpq)))).trans
      exact le_of_eq (by ring)

end Compressed
end LetterVI.Hierarchy
