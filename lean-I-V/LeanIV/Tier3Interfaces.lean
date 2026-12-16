module
public import Mathlib.Analysis.InnerProductSpace.LinearMap
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Analysis.Calculus.Deriv.Basic
public import Mathlib.MeasureTheory.Integral.Bochner.Basic
public import Mathlib.Algebra.MvPolynomial.Eval

public section
set_option autoImplicit false

/-! External inputs, indexed by the actual objects. No instances are supplied.
These signatures describe the consequences used by the papers. All physical
interpretations of the predicates must be supplied and justified separately. -/
namespace LeanIV.Tier3
open Set MeasureTheory

section Operators
variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
abbrev Op (H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℂ H] := H →L[ℂ] H
abbrev Un (H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℂ H] := H ≃ₗᵢ[ℂ] H
abbrev Alg (H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℂ H] := Set (Op H)

def cyclic (M : Alg H) (Ω : H) := Dense {x | ∃ A ∈ M, A Ω = x}
def separating (M : Alg H) (Ω : H) := ∀ A ∈ M, A Ω = 0 → A = 0
def transport (U : H → H) (M : Alg H) : Alg H :=
  {B | ∃ A ∈ M, ∀ x, B (U x) = U (A x)}
def commutant (M : Alg H) : Alg H :=
  {B | ∀ A ∈ M, ∀ x, B (A x) = A (B x)}

structure Flow (H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℂ H] where
  act : ℝ → Un H
  zero : ∀ x, act 0 x = x
  add : ∀ s t x, act (s+t) x = act s (act t x)
  strong : ∀ x, Continuous (fun t => act t x)

structure Semantics (H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℂ H] where
  vonNeumann : Alg H → Prop
  modular : Alg H → H → Flow H → (H → H) → Prop
  positiveEnergy : Flow H → Prop
  logGenerator : Alg H → Alg H → H → Flow H → Prop
  factor : Alg H → Prop
  typeIII₁ : Alg H → Prop

structure Standard (S : Semantics H) (M : Alg H) (Ω : H) : Prop where
  algebra : S.vonNeumann M
  unit : ‖Ω‖ = 1
  dense : cyclic M Ω
  faithful : separating M Ω

/-- Modular time has rapidity normalization D(r) = Δ^(-ir/2π). -/
structure TT (S : Semantics H) : Prop where
  polar : ∀ M Ω, Standard S M Ω → ∃ (D : Flow H) (J : H → H),
    S.modular M Ω D J ∧ Isometry J ∧ Function.Involutive J ∧
    (∀ z : ℂ, ∀ x, J (z • x) = star z • J x) ∧ J Ω = Ω ∧
    transport J M = commutant M ∧ ∀ r, transport (D.act r) M = M ∧ D.act r Ω = Ω

structure BOR (S : Semantics H) : Prop where
  scale : ∀ M Ω D J (T : Flow H), Standard S M Ω → S.modular M Ω D J →
    S.positiveEnergy T → (∀ a, T.act a Ω = Ω) →
    (∀ a ≥ 0, transport (T.act a) M ⊆ M) →
    (∀ r a x, D.act r (T.act a x) = T.act (Real.exp r * a) (D.act r x)) ∧
    (∀ a x, J (T.act a x) = T.act (-a) (J x))

structure HalfSided (S : Semantics H) (N M : Alg H) (Ω : H) (D : Flow H) : Prop where
  small : Standard S N Ω
  large : Standard S M Ω
  sub : N ⊆ M
  modular : ∃ J, S.modular M Ω D J
  inward : ∀ r ≥ 0, transport (D.act r) N ⊆ N

/-- Bounded vector state specialization of Araki--Zsidó Theorem 2.1.
The log predicate refers to the closure of the difference on the common logarithm domain. -/
structure AZ (S : Semantics H) : Prop where
  reconstruction : ∀ N M Ω D, HalfSided S N M Ω D →
    ∃ T : Flow H, S.positiveEnergy T ∧ S.logGenerator N M Ω T ∧
      (∀ a, T.act a Ω = Ω) ∧ transport (T.act 1) M = N ∧
      ∀ r a x, D.act r (T.act a x) = T.act (Real.exp r * a) (D.act r x)

/-- Local scaling + trivial-centralizer argument (Part V, S05--S06), separated from
the cited Araki--Zsidó theorem `AZ`. -/
structure ProperFactorIII1 (S : Semantics H) : Prop where
  typeOfProperFactor : ∀ N M Ω D, HalfSided S N M Ω D → S.factor M → N ≠ M →
    S.typeIII₁ M ∧ S.typeIII₁ N

/-- Region labels for the four-dimensional cover, with a chosen full turn. -/
structure Geometry (O G : Type*) where
  inside : O → O → Prop
  spacelike : O → O → Prop
  cone : O → Prop
  boundedRegion : O → Prop
  wedge : O → Prop
  action : G → O → O
  boost : O → ℝ → G
  fullTurn : G

def normalLocal (A B : Alg H) (Γ : Un H) :=
  ∀ a ∈ A, ∀ b ∈ B, ∀ e f : Bool,
    (∀ x, Γ (a x) = (if e then -a (Γ x) else a (Γ x))) →
    (∀ x, Γ (b x) = (if f then -b (Γ x) else b (Γ x))) →
    ∀ x, a (b x) = (if e && f then -b (a x) else b (a x))

variable {O G : Type*}

structure FieldNet (S : Semantics H) (g : Geometry O G)
    (F : O → Alg H) (Ω : H) (Γ : Un H) (D : O → Flow H) : Prop where
  vn : ∀ o, S.vonNeumann (F o)
  isotone : ∀ u v, g.inside u v → F u ⊆ F v
  unit : ‖Ω‖ = 1
  cones : ∀ o, g.cone o → cyclic (F o) Ω
  grading : Function.Involutive Γ ∧ Γ Ω = Ω ∧ ∀ o, transport Γ (F o) = F o
  locality : ∀ u v, g.spacelike u v → normalLocal (F u) (F v) Γ
  standardWedge : ∀ w, g.wedge w → Standard S (F w) Ω ∧ ∃ J, S.modular (F w) Ω (D w) J
  covariance : ∀ w, g.wedge w → ∀ r o,
    transport ((D w).act r) (F o) = F (g.action (g.boost w r) o)

structure «GL» (S : Semantics H) (g : Geometry O G)
    (minkowskiCover : Geometry O G → Prop)
    (positiveRep : (G → Un H) → Prop) : Prop where
  restricted : minkowskiCover g → ∀ F Ω Γ D, FieldNet S g F Ω Γ D →
    ∃ U : G → Un H, positiveRep U ∧ (∀ w, g.wedge w → ∀ r, U (g.boost w r) = (D w).act r)
      ∧ U g.fullTurn = Γ

def wedgeIntersection (g : Geometry O G) (W : O → Alg H) (o : O) : Alg H :=
  {A | ∀ w, g.wedge w → g.inside o w → A ∈ W w}

structure LMR (g : Geometry O G)
    (freeIrreducibleInfiniteSpin : Geometry O G → (O → Alg H) → H → Prop) : Prop where
  intersections : ∀ W Ω, freeIrreducibleInfiniteSpin g W Ω →
    (∀ o, g.cone o → cyclic (wedgeIntersection g W o) Ω) ∧
    (∀ o, g.boundedRegion o → ∀ A ∈ wedgeIntersection g W o,
      ∃ z : ℂ, ∀ x, A x = z • x)

structure StateDuality (State : Type*) (N : Alg H)
    (agrees : State → State → Alg H → Prop) (effect : Op H → Prop)
    (eval : State → Op H → ℝ) (α : Op H → Op H) (d : ℝ) : Prop where
  dual : IsLUB {r | ∃ ρ η E, agrees ρ η N ∧ E ∈ N ∧ effect E ∧
    r = |eval ρ (α E) - eval η (α E)|} d

/-- External dilation input for a specified unital completely positive map.
The predicate on representations includes the unital star homomorphism laws. -/
structure Stinespring {A K : Type*} [NormedAddCommGroup K] [InnerProductSpace ℂ K]
    (Φ : A → Op H) (representation : (A → Op K) → Prop) where
  π : A → Op K
  rep : representation π
  V : H →ₗᵢ[ℂ] K
  compress : ∀ a x y, inner ℂ (V x) (π a (V y)) = inner ℂ x (Φ a y)

end Operators

structure NSV : Prop where
  propagate : ∀ (D : ℕ → ℝ → ℂ) (M : ℕ → ℝ) (q : ℕ) (μ x h B C : ℝ),
    0 ≤ μ → (∀ i, 0 < M i) → (∀ i, i < q → M (i+1) ≤ μ*M i) →
    (∀ i, i < q → ∀ t ∈ Icc (0:ℝ) 1, HasDerivAt (D i) (D (i+1) (x+h*t)) (x+h*t)) →
    (∀ i, ∀ t ∈ Icc (0:ℝ) 1, ‖D i (x+h*t)‖ ≤ M i) →
    IsLUB (range fun i => ‖D i x‖ / (Real.exp 1 ^ i*M i)) B →
    IsLUB (range fun i => ‖D i (x+h)‖ / (Real.exp 1 ^ i*M i)) C →
    C ≤ max B (Real.exp (-(q:ℝ))) * Real.exp (Real.exp 1*μ*|h|)

/-- Abstract binary quadratic lower bound; Araki relative entropy is not formalized here. -/
structure Pinsker (loss : ℝ → ℝ) : Prop where
  binary : ∀ p ∈ Icc (0:ℝ) 1, 2*(p-1/2)^2 ≤ loss p

abbrev Space (n : ℕ) := Fin n → ℝ
def moments {n : ℕ} (μ : Measure (Space n)) :=
  IsFiniteMeasure μ ∧ ∀ p : MvPolynomial (Fin n) ℝ, Integrable (fun x => p.eval x) μ

/-- Standard basis, zero coordinates removed, only the L² consequence requested. -/
structure DeJeu : Prop where
  joint : ∀ n (μ : Measure (Space n)), moments μ →
    (∀ i : Fin n, ¬ Summable (fun m : ℕ =>
      (∫ x, (x i) ^ (2*(m+1)) ∂μ) ^ (-1 / (2*((m:ℝ)+1)) : ℝ))) →
    (∀ ν : Measure (Space n), moments ν →
      (∀ p : MvPolynomial (Fin n) ℝ, (∫ x, p.eval x ∂μ) = ∫ x, p.eval x ∂ν) → μ = ν) ∧
    (∀ f : Space n → ℝ, MemLp f 2 μ → ∀ ε > (0:ℝ),
      ∃ p : MvPolynomial (Fin n) ℝ, (∫ x, (f x - p.eval x)^2 ∂μ) < ε)

end LeanIV.Tier3
end
