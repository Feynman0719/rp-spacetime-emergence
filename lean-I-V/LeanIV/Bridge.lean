module
public import LeanIV.Common
public import LeanIV.Part1
public import LeanIV.Part2
public import LeanIV.Tier3Interfaces

public section
set_option autoImplicit false
namespace LeanIV

/-- The weak estimate used here is discharged by the jet proof, with no
external witness. All other external structures remain uninstantiated. -/
theorem verifiedNSV : Tier3.NSV :=
  ⟨fun D M q _ _ _ _ _ => Part2.bangSupremum q D M⟩

theorem greenDiverges :
    ¬ Summable (fun j : ℕ => 1 / (Part2.majorant (j+1) / Part2.majorant j)) := by
  apply Part1.carlemanLinear _ (c := 1) zero_lt_one
  · intro j
    rw [Part2.ratio]
    positivity
  · intro j hj
    rw [Part2.ratio]
    have h : (1:ℝ) ≤ j := by exact_mod_cast hj
    linarith

theorem flippedGuess (p q s : ℝ) :
    ((1+s)/2)*((p+(1-q))/2) + ((1-s)/2)*((1-p+q)/2) = (1+s*(p-q))/2 := by
  ring

/-- Normal functional duality is used in its local form. Each dual
evaluation is a signed score scaled by twice a Jordan mass at most 1/2.
The upper estimate uses the converse state-pair construction. -/
theorem binaryFromDistance {I : Type*} (S : Set ℝ) (dist : I → ℝ) (F : I → Set ℝ)
    {s d : ℝ} (hs : 0 < s) (symm : ∀ x ∈ S, -x ∈ S)
    (h : IsLUB (Set.range dist) d)
    (dual : ∀ i, IsLUB (abs '' F i) (dist i))
    (jordan : ∀ i, ∀ z ∈ F i, ∃ x ∈ S, ∃ a ∈ Set.Icc (0:ℝ) (1/2), z = 2*a*x)
    (pair : ∀ x ∈ S, ∃ i, |x| ≤ dist i) :
    IsLUB ((fun x => (1+s*x)/2) '' S) ((1+s*d)/2) := by
  apply optimalBinary _ symm hs
  constructor
  · rintro _ ⟨x,hx,rfl⟩
    obtain ⟨i,hi⟩ := pair x hx
    exact hi.trans (h.1 (Set.mem_range_self i))
  · intro b hb
    apply h.2
    rintro _ ⟨i,rfl⟩
    apply (dual i).2
    rintro _ ⟨z,hz,rfl⟩
    obtain ⟨x,hx,a,⟨lo,hi⟩,rfl⟩ := jordan i z hz
    rw [abs_mul, abs_of_nonneg (show 0 ≤ 2*a by positivity)]
    exact (mul_le_of_le_one_left (abs_nonneg x) (by linarith)).trans
      (hb (Set.mem_image_of_mem _ hx))

end LeanIV
end
