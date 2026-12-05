import Mathlib

/-!
A finite-support witness can be grouped by a finite projected coordinate
without assuming the full configuration space is finite.
-/
open scoped BigOperators
namespace Asterion

noncomputable def fiberTerms {I X : Type*} [Fintype I]
    (p : I → X) (x : X) : Finset I := by
  classical
  exact Finset.univ.filter (fun i => p i = x)

theorem sum_fiberTerms_card {I X : Type*} [Fintype I] [Fintype X]
    (p : I → X) :
    (∑ x, (fiberTerms p x).card) = Fintype.card I := by
  classical
  unfold fiberTerms
  simp only [Finset.card_filter]
  rw [Finset.sum_comm]
  simp

theorem sum_fiberTerms_weight {I X : Type*} [Fintype I] [Fintype X]
    (p : I → X) (c : I → ℂ) (test : X → ℂ) :
    (∑ x, (∑ i ∈ fiberTerms p x, c i) * test x) =
      ∑ i, c i * test (p i) := by
  classical
  unfold fiberTerms
  simp only [Finset.sum_mul, Finset.sum_filter]
  rw [Finset.sum_comm]
  simp

theorem fiberTerms_admissible {I X : Type*} [Fintype I]
    (p : I → X) (A : X → Prop) (h : ∀ i, A (p i))
    (x : X) (i : I) (hi : i ∈ fiberTerms p x) : A x := by
  classical
  have he : p i = x := (Finset.mem_filter.mp hi).2
  rw [← he]
  exact h i

end Asterion

#print axioms Asterion.sum_fiberTerms_card
#print axioms Asterion.sum_fiberTerms_weight
#print axioms Asterion.fiberTerms_admissible
