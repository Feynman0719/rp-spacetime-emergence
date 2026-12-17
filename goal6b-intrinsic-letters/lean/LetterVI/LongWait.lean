import LetterVI.Reference
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Order.Interval.Finset.Nat

namespace LetterVI.LongWait

/-! A time-ordered fourth derivative, two calibrations and finite pulses. -/
open LetterVI.Response
open scoped InnerProductSpace ComplexConjugate
noncomputable section
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
local notation "Op" => H →L[ℂ] H

def symmetric (A : Op) := ∀ u v : H, ⟪u,A v⟫_ℂ = ⟪A u,v⟫_ℂ
def skew (A : Op) := ∀ u v : H, ⟪u,A v⟫_ℂ = -⟪A u,v⟫_ℂ

theorem skew_pair {A B : Op} (ha : symmetric A) (hb : symmetric B) :
    skew (bracket A B) := by
  intro u v
  simp only [bracket, sub_apply, mul_apply_eq_comp, inner_sub_right, inner_sub_left]
  rw [ha, hb, hb, ha, neg_sub]

theorem symmetric_pair {X C : Op} (hx : symmetric X) (hc : skew C) :
    symmetric (bracket X C) := by
  intro u v
  simp only [bracket, sub_apply, mul_apply_eq_comp, inner_sub_right, inner_sub_left]
  rw [hx, hc, hc, hx, neg_sub_neg]

theorem exterior (Ω : H) {A B Y : Op} (ha : symmetric A) (hb : symmetric B)
    (hy : symmetric Y) :
    (⟪Ω,bracket A (bracket B Y) Ω⟫_ℂ).re =
      2*((⟪B (A Ω),Y Ω⟫_ℂ).re - (⟪A Ω,Y (B Ω)⟫_ℂ).re) := by
  have h := second_formula Ω A (bracket B Y) (ha Ω) (skew_pair hb hy Ω)
  have he : (⟪A Ω,bracket B Y Ω⟫_ℂ).re =
       (⟪B (A Ω),Y Ω⟫_ℂ).re - (⟪A Ω,Y (B Ω)⟫_ℂ).re := by
    rw [bracket, sub_apply, mul_apply_eq_comp, mul_apply_eq_comp, inner_sub_right,
        hb, Complex.sub_re]
  rw [he] at h
  exact neg_injective (by rw [h]; ring)

def phi (Ω : H) (A B X C : Op) :=
  (⟪Ω,bracket A (bracket B (bracket X C)) Ω⟫_ℂ).re

theorem expand (Ω : H) {A B X C : Op} (ha : symmetric A) (hb : symmetric B)
    (hx : symmetric X) (hc : skew C) :
    phi Ω A B X C = 2*((⟪B (A Ω),X (C Ω)⟫_ℂ).re + (⟪C (B (A Ω)),X Ω⟫_ℂ).re -
      (⟪A Ω,X (C (B Ω))⟫_ℂ).re - (⟪C (A Ω),X (B Ω)⟫_ℂ).re) := by
  rw [phi, exterior Ω ha hb (symmetric_pair hx hc)]
  simp only [bracket, sub_apply, mul_apply_eq_comp, inner_sub_right, Complex.sub_re]
  rw [hc (B (A Ω)) (X Ω), hc (A Ω) (X (B Ω)), Complex.neg_re, Complex.neg_re]
  ring

theorem quadratic (Ω g : H) {A B X C : Op} (ha : symmetric A) (hb : symmetric B)
    (hx : symmetric X) (hc : skew C) (hu : C (A Ω) = 0) (hv : C (B Ω) = 0)
    (hw : B (A Ω) = g) (h0 : C Ω = (2:ℂ) • g) (hg : C g = (-2:ℂ) • Ω) :
    phi Ω A B X C = 4*((⟪g,X g⟫_ℂ).re - (⟪Ω,X Ω⟫_ℂ).re) := by
  rw [expand Ω ha hb hx hc, hu, hv, hw, h0, hg]
  simp [inner_smul_left, inner_smul_right, Complex.mul_re]
  ring

theorem column (Ω g : H) {A B X C : Op} (ha : symmetric A) (hb : symmetric B)
    (hx : symmetric X) (hc : skew C) (hu : C (A Ω) = 0) (hv : C (B Ω) = 0)
    (h0 : C Ω = 0) (hw : C (B (A Ω)) = (2:ℂ) • g) :
    phi Ω A B X C = 4*(⟪g,X Ω⟫_ℂ).re := by
  rw [expand Ω ha hb hx hc, hu, hv, h0, hw]
  simp [inner_smul_left, Complex.mul_re]
  ring

theorem annihilate (F G : Op) (u : H) (hf : F u = u) (hg : G u = u) :
    bracket F G u = 0 := by
  simp [bracket,mul_apply_eq_comp,hf,hg]

theorem qrow (F G : Op) (Ω g : H) (hf : ∀ x, F (F x) = x) (hg : ∀ x, G (G x) = x)
    (h₁ : F (G Ω) = g) (h₂ : G (F Ω) = -g) :
    bracket F G Ω = (2:ℂ) • g ∧ bracket F G g = (-2:ℂ) • Ω := by
  have a : G g = -F Ω := by
    calc
      _ = G (-G (F Ω)) := by rw [h₂, neg_neg]
      _ = _ := by rw [map_neg,hg]
  have b : F g = G Ω := by rw [← h₁,hf]
  simp only [bracket, sub_apply, mul_apply_eq_comp,h₁,h₂,a,b,map_neg,hf,hg]
  constructor <;> module

theorem vrow (F G : Op) (Ω g z : H) (hf : ∀ x, F (F x) = x) (hg : ∀ x, G (G x) = x)
    (h₀ : F (G Ω) = G (F Ω)) (h₁ : F g = z) (h₂ : G g = Complex.I • z) :
    bracket F G Ω = 0 ∧ bracket F G ((-Complex.I) • g) = (2:ℂ) • g := by
  have a : G z = (-Complex.I) • g := by
    have p : z = (-Complex.I) • G g := by
      rw [h₂, smul_smul, neg_mul, Complex.I_mul_I, neg_neg, one_smul]
    rw [p, map_smul, hg]
  have b : F z = g := by rw [← h₁,hf]
  constructor
  · rw [bracket,sub_apply,mul_apply_eq_comp,mul_apply_eq_comp,h₀, sub_self]
  · rw [map_smul,bracket,sub_apply,mul_apply_eq_comp,mul_apply_eq_comp,h₁,h₂,
        map_smul,b,a,smul_sub,smul_smul,smul_smul,neg_mul,Complex.I_mul_I,
        neg_mul_neg,Complex.I_mul_I]
    module

theorem pulse_difference (D X : Op) :
    ((X+D*X*D) + Complex.I • (D*X-X*D)) -
      ((X+D*X*D) - Complex.I • (D*X-X*D)) =
      (2:ℂ) • Complex.I • bracket D X := by
  unfold bracket
  module

theorem kick_budget (p q a ε : ℝ) (h : -2*p+2*q=a) (ha : |a| ≤ 4*ε) (hq : |q| ≤ ε) :
    |p| ≤ 3*ε := by
  rw [abs_le] at *
  constructor <;> linarith

theorem swap_error (c₁ c₂ c₃ c₄ δ : ℝ)
    (e₁ : |c₁| ≤ 4*δ) (e₂ : |c₂| ≤ 6*δ) (e₃ : |c₃| ≤ 4*δ) (e₄ : |c₄| ≤ 4*δ) :
    |2*(c₁+c₂-c₃-c₄)| ≤ 36*δ := by
  rw [abs_le] at *
  constructor <;> linarith

theorem time_constant {r s δ c d t : ℝ} (hr : 0 ≤ r) (hp : 0 ≤ c*d)
    (h₁ : 4*r ≤ δ) (h₂ : 4*s ≤ δ) (ht : 0 < t) (he : t*t = 1+t)
    (hu : c^2+d^2 = 1) :
    2*r*c*d+s*d^2 ≤ t*δ/4 := by
  have i := Reference.norm_budget (r := 1) (s := 1) ht hu (by nlinarith)
  have hδ : 0 ≤ δ := by linarith
  nlinarith [mul_le_mul_of_nonneg_right h₁ hp,
    mul_le_mul_of_nonneg_right h₂ (sq_nonneg d),mul_le_mul_of_nonneg_right i hδ]

theorem one_kick_blind (v ψ : H) (h : ⟪ψ,v⟫_ℂ = 0) :
    ⟪v,InnerProductSpace.rankOne ℂ ψ ψ v⟫_ℂ = 0 := by
  simp [InnerProductSpace.rankOne_apply, h]

theorem one_kick_nonzero (ψ : H) (h : ‖ψ‖ = 1) :
    InnerProductSpace.rankOne ℂ ψ ψ ≠ 0 := by
  intro e
  have s : InnerProductSpace.rankOne ℂ ψ ψ ψ = ψ := by
    simp [InnerProductSpace.rankOne_apply, inner_self_eq_norm_sq_to_K, h]
  rw [e, zero_apply] at s
  rw [← s,norm_zero] at h
  exact zero_ne_one h

theorem collision {a b c d t u : ℤ} (e : a ≠ c)
    (h : a*t+b = c*t+d) (k : a*u+b = c*u+d) : t = u := by
  have q : (a-c)*(t-u)=0 := by linear_combination h - k
  exact sub_eq_zero.mp ((mul_eq_zero.mp q).resolve_left (sub_ne_zero.mpr e))

theorem free_scale (S : Finset ℕ) (j m : ℕ) (size : S.card ≤ m) :
    ∃ t, j ≤ t ∧ t ≤ j+m ∧ t ∉ S := by
  by_contra! failAt
  have sub : Finset.Icc j (j+m) ⊆ S := by
    intro t ht
    exact failAt t (Finset.mem_Icc.mp ht).1 (Finset.mem_Icc.mp ht).2
  have bad := (Finset.card_le_card sub).trans size
  rw [Nat.card_Icc] at bad
  omega

theorem prefix_budget {j s n a : ℕ} (low : 1 ≤ j) (width : s ≤ 17)
    (past : n ≤ 1 + 17*(j-1)) (pairs : a ≤ 136) :
    j + s*n + a ≤ 290*j := by
  have h := Nat.mul_le_mul width past
  omega

theorem finite_error (n ε : ℝ) :
    n*(ε/4)^2 + 2*n*(2*(ε/4)^2) + n*(n-1)*(2*(ε/2)^2) =
      n*(8*n-3)*ε^2/16 := by ring

end
end LetterVI.LongWait
