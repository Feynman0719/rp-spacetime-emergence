import Mathlib.Analysis.InnerProductSpace.LinearMap
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.Ring

namespace LetterVI.Warp

/-! Paired vacuum columns and the antisymmetric two-particle coefficient. -/
open scoped InnerProductSpace ComplexConjugate
noncomputable section

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

theorem transported_columns (Ω : H) (U : H ≃ₗᵢ[ℂ] H) (fix : U Ω = Ω)
    (X Y : H → H) (e : X Ω = Y Ω) : U (X (U.symm Ω)) = U (Y (U.symm Ω)) := by
  rw [U.symm_apply_eq.mpr fix.symm, e]

theorem mixed_pairing (Ω : H) (U V : H ≃ₗᵢ[ℂ] H)
    (A B C D : H → H) (h : A Ω = B Ω) (k : C Ω = D Ω) :
    ⟪U (A Ω),V (C Ω)⟫_ℂ = ⟪U (B Ω),V (D Ω)⟫_ℂ := by rw [h,k]

def two (z a b c d : ℂ) := z*a*d + conj z*b*c

theorem antisymmetric (z a b c d : ℂ) :
    two z a b c d - two z c d a b = (z-conj z)*(a*d-b*c) := by
  unfold two
  ring

theorem noncommuting {z a b c d : ℂ} (phase : z ≠ conj z) (det : a*d ≠ b*c) :
    two z a b c d ≠ two z c d a b := by
  rw [← sub_ne_zero, antisymmetric]
  exact mul_ne_zero (sub_ne_zero.mpr phase) (sub_ne_zero.mpr det)

theorem translates {a b u v : ℂ} (ha : a ≠ 0) (hb : b ≠ 0) (h : v ≠ u) :
    a*(b*v) ≠ b*(a*u) := by
  rw [← mul_assoc, ← mul_assoc, mul_comm b a]
  exact fun e => h (mul_left_cancel₀ (mul_ne_zero ha hb) e)

theorem sine_factor (a b c d : ℂ) (x : ℝ) :
    let z := (Real.cos x : ℂ) + (Real.sin x : ℂ)*Complex.I
    two z a b c d - two z c d a b =
      2*Complex.I*(Real.sin x : ℂ)*(a*d-b*c) := by
  dsimp
  rw [antisymmetric, map_add, map_mul, Complex.conj_ofReal, Complex.conj_ofReal, Complex.conj_I]
  ring

theorem cube_phase {z : ℂ} (n : z ≠ 1) (c : z*z*z = 1) :
    z*z+z+1 = 0 := by
  apply (mul_eq_zero.mp (show (z-1)*(z*z+z+1) = 0 by
    calc
      _ = z*z*z-1 := by ring
      _ = 0 := sub_eq_zero.mpr c)).resolve_left
  exact sub_ne_zero.mpr n

section Odd

variable {A : Type*} [Ring A] (θ : A →+* A) (ω : A →+ ℂ)

theorem odd_word_sign (xs : List A) (h : ∀ x ∈ xs, θ x = -x) :
    θ xs.prod = (-1 : A)^xs.length * xs.prod := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have s := h x (List.mem_cons_self ..)
    have t := ih (fun z hz => h z (List.mem_cons_of_mem _ hz))
    rw [List.prod_cons, map_mul, s, t, List.length_cons, pow_succ]
    rw [neg_mul, ← mul_assoc x, ← ((Commute.one_left x).neg_left.pow_left xs.length).eq,
      mul_neg_one, neg_mul, mul_assoc]

theorem odd_word_zero (fix : ∀ x, ω (θ x) = ω x) (xs : List A)
    (h : ∀ x ∈ xs, θ x = -x) (n : Odd xs.length) : ω xs.prod = 0 := by
  have e := fix xs.prod
  rw [odd_word_sign θ xs h, n.neg_one_pow, neg_one_mul, map_neg] at e
  exact neg_eq_self.mp e

def comm (a b : A) := a*b-b*a

theorem odd_double (a b c : A) (ha : θ a = -a) (hb : θ b = -b) (hc : θ c = -c) :
    θ (comm a (comm b c)) = -comm a (comm b c) := by
  simp only [comm, map_sub, map_mul, ha, hb, hc, neg_mul, mul_neg, neg_neg]
  abel

theorem no_second (fix : ∀ x, ω (θ x) = ω x) (a b c : A)
    (ha : θ a = -a) (hb : θ b = -b) (hc : θ c = -c) :
    ω (comm a (comm b c)) = 0 := by
  have e := fix (comm a (comm b c))
  rw [odd_double θ a b c ha hb hc, map_neg] at e
  exact neg_eq_self.mp e

theorem third_words (x y a b : A) :
    comm x (comm y (comm a b)) = x*y*a*b-x*y*b*a-x*a*b*y+x*b*a*y
      -y*a*b*x+y*b*a*x+a*b*y*x-b*a*y*x := by
  simp only [comm, mul_sub, sub_mul, mul_assoc]
  abel

theorem kernel_central [HasUniqueDiv A] (sq : ∀ x, θ (θ x) = x) (p : A)
    (kill : ∀ x, θ x = -x → p*x = 0 ∧ x*p = 0)
    (reduce : ∀ y, θ y = y → p*y = y*p) (x : A) : p*x = x*p := by
  obtain ⟨a,b⟩ := kill (x-θ x) (by rw [map_sub, sq, neg_sub])
  rw [mul_sub, sub_eq_zero] at a
  rw [sub_mul, sub_eq_zero] at b
  have e := reduce (x+θ x) (by rw [map_add, sq, add_comm])
  rw [mul_add, add_mul, ← a, ← b, ← two_nsmul, ← two_nsmul] at e
  exact (nsmul_right_inj (by decide : (2 : ℕ) ≠ 0)).mp e

end Odd

end

end LetterVI.Warp
