import Mathlib

/-!
Standalone draft; NOT kernel-checked. No changes to upstream GRH source.
The first lemma isolates the finite orbit budget. The second composes
cross-multiplied budgets without rounding at intermediate stages.
-/
open scoped BigOperators
namespace Asterion

theorem exists_minimum_selector
    {O F : Type*} [Fintype O] [Fintype F] [Nonempty F]
    (cost : O → F → ℕ) :
    ∃ pick : O → F,
      (∀ o f, cost o (pick o) ≤ cost o f) ∧
      Fintype.card F * (∑ o, cost o (pick o)) ≤
        ∑ o, ∑ f, cost o f := by
  classical
  have h : ∀ o : O, ∃ f : F, ∀ g : F, cost o f ≤ cost o g := by
    intro o
    obtain ⟨f, _, hf⟩ :=
      Finset.exists_min_image Finset.univ (cost o) Finset.univ_nonempty
    exact ⟨f, fun g => hf g (Finset.mem_univ g)⟩
  choose pick hp using h
  refine ⟨pick, hp, ?_⟩
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro o _
  calc
    Fintype.card F * cost o (pick o) =
        ∑ f : F, cost o (pick o) := by simp [Nat.mul_comm]
    _ ≤ ∑ f : F, cost o f :=
      Finset.sum_le_sum (fun f _ => hp o f)

-- Avoid natural-number division: cancel the strictly positive middle volume.
theorem compose_budget {v₀ v₁ v₂ c₀ c₁ c₂ q₁ q₂ : ℕ}
    (hv : 0 < v₁)
    (h₁ : v₀ * c₁ ≤ v₁ * q₁ * c₀)
    (h₂ : v₁ * c₂ ≤ v₂ * q₂ * c₁) :
    v₀ * c₂ ≤ v₂ * (q₁ * q₂) * c₀ := by
  have h : v₁ * (v₀ * c₂) ≤ v₁ * (v₂ * (q₁ * q₂) * c₀) := by
    calc
      v₁ * (v₀ * c₂) = v₀ * (v₁ * c₂) := by ring
      _ ≤ v₀ * (v₂ * q₂ * c₁) := Nat.mul_le_mul_left _ h₂
      _ = (v₂ * q₂) * (v₀ * c₁) := by ring
      _ ≤ (v₂ * q₂) * (v₁ * q₁ * c₀) := Nat.mul_le_mul_left _ h₁
      _ = v₁ * (v₂ * (q₁ * q₂) * c₀) := by ring
  exact Nat.le_of_mul_le_mul_left h hv

end Asterion

#print axioms Asterion.exists_minimum_selector
#print axioms Asterion.compose_budget
