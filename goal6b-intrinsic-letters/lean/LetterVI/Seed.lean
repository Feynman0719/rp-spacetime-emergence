import LetterVI.Axial
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum

namespace LetterVI.Seed
/-! Decoding finite-alphabet markers and spanning a compressed matrix corner. -/
variable {A : Type*} [Ring A]

theorem square {p q : A} (hp : p * p = p) (hq : q * q = q)
    (a : p * q = 0) (b : q * p = 0) :
    (p-q)*(p-q) = p + q := by
  rw [sub_mul, mul_sub, mul_sub, hp, hq, a, b]
  abel

theorem cubic {p q : A} (hp : p * p = p) (hq : q * q = q)
    (a : p * q = 0) (b : q * p = 0) :
    (p-q)^3 = p-q := by
  rw [pow_succ, pow_two, square hp hq a b, add_mul, mul_sub, mul_sub, hp, hq, a, b]
  abel

theorem binary_read {e q r : A} (he : e*q=q) (he' : q*e=q) (hr : e*r=0) :
    e*(q+r)*e = q := by rw [mul_add, he, hr, add_zero, he']

theorem undo_corner {s t : A} (h : t*s=1) (x : A) : t*(s*x*t)*s=x := by
  rw [← mul_assoc t, ← mul_assoc t, h, one_mul, mul_assoc, h, mul_one]

variable [Algebra ℂ A]

theorem ternary_read {p q : A} (hp : p * p = p) (hq : q * q = q)
    (a : p * q = 0) (b : q * p = 0) :
    (2:ℂ)⁻¹ • ((p-q)^2+(p-q))=p ∧ (2:ℂ)⁻¹ • ((p-q)^2-(p-q))=q := by
  rw [pow_two, square hp hq a b]
  constructor <;> module

theorem ternary_membership (N : Subalgebra ℂ A) {p q : A} (hp : p * p = p)
    (hq : q * q = q) (a : p * q = 0) (b : q * p = 0) (h : p-q ∈ N) :
    p ∈ N ∧ q ∈ N := by
  obtain ⟨m,n⟩ := ternary_read hp hq a b
  exact ⟨m ▸ N.toSubmodule.smul_mem (2:ℂ)⁻¹ (N.add_mem (N.pow_mem h 2) h),
         n ▸ N.toSubmodule.smul_mem (2:ℂ)⁻¹ (N.sub_mem (N.pow_mem h 2) h)⟩

theorem full_corner (N : Subalgebra ℂ A) {s t : A} (h : t*s=1) (hs : s ∈ N)
    (ht : t ∈ N) (x : A) (hx : s*x*t ∈ N) : x ∈ N := by
  have a := N.mul_mem (N.mul_mem ht hx) hs
  rwa [undo_corner h x] at a

theorem corner_read {v w f z : A} (h : w*v=f) (hz : f*z=z) {c : ℂ} (hc : c ≠ 0) :
    c⁻¹ • (w*(c • (v*z))) = z := by
  rw [mul_smul_comm, inv_smul_smul₀ hc, ← mul_assoc, h, hz]

theorem coefficient (M : Submodule ℂ A) {a : ℂ} (ha : a ≠ 0) {x : A}
    (hx : a • x ∈ M) : x ∈ M := by
  simpa only [inv_smul_smul₀ ha] using M.smul_mem a⁻¹ hx

theorem all_slots {J : Type*} [DecidableEq J] [Fintype J]
    (M : Submodule ℂ A) (r : J → J → A) (c d : J → J → ℂ)
    (nz : ∀ i j, i ≠ j → c i j ≠ 0)
    (obs : ∀ i j, i ≠ j → c i j • r i j ∈ M)
    (relation : ∀ i, r i i = ∑ j ∈ Finset.univ.erase i, d i j • r i j) :
    ∀ i j, r i j ∈ M := by
  intro i j
  by_cases h : i=j
  · subst j
    rw [relation i]
    apply M.sum_mem
    intro l hl
    have h' := (Finset.mem_erase.mp hl).1.symm
    exact M.smul_mem _ (coefficient M (nz i l h') (obs i l h'))
  · exact coefficient M (nz i j h) (obs i j h)

end LetterVI.Seed
