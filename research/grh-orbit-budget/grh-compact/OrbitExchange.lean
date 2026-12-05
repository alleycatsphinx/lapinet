import Mathlib

/-!
Abstract normalized orbit exchange. This file is deliberately independent
of the GRH source imports. No claim of kernel verification until an audit
has returned exit status zero.
-/
open scoped BigOperators
namespace Asterion

-- Constancy of the *product* is sufficient; neither factor is assumed constant.
theorem orbit_sum_eq_card_mul
    {O F : Type*} [Fintype O] [Fintype F]
    (a k : O → F → ℂ) (pick : O → F)
    (h : ∀ o f, k o f * a o f = k o (pick o) * a o (pick o)) :
    (∑ o, ∑ f, k o f * a o f) =
      (Fintype.card F : ℂ) * ∑ o, k o (pick o) * a o (pick o) := by
  classical
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro o _
  calc
    (∑ f : F, k o f * a o f) =
        ∑ _f : F, k o (pick o) * a o (pick o) := by
      apply Finset.sum_congr rfl
      intro f _
      exact h o f
    _ = _ := by simp [nsmul_eq_mul]

theorem exists_budgeted_orbit_selector
    {O F : Type*} [Fintype O] [Fintype F] [Nonempty F]
    (cost : O → F → ℕ) (a k : O → F → ℂ) (outMultiplicity : ℕ)
    (h : ∀ o f g, k o f * a o f = k o g * a o g) :
    ∃ pick : O → F,
      (∀ o f, cost o (pick o) ≤ cost o f) ∧
      (∑ o, ∑ f, k o f * a o f) =
        (Fintype.card F : ℂ) * ∑ o, k o (pick o) * a o (pick o) ∧
      Fintype.card F * (outMultiplicity * ∑ o, cost o (pick o)) ≤
        outMultiplicity * ∑ o, ∑ f, cost o f := by
  classical
  have hm : ∀ o : O, ∃ f : F, ∀ g : F, cost o f ≤ cost o g := by
    intro o
    obtain ⟨f, _, hf⟩ :=
      Finset.exists_min_image Finset.univ (cost o) Finset.univ_nonempty
    exact ⟨f, fun g => hf g (Finset.mem_univ g)⟩
  choose pick hp using hm
  have hb : Fintype.card F * (∑ o, cost o (pick o)) ≤
      ∑ o, ∑ f, cost o f := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro o _
    calc
      Fintype.card F * cost o (pick o) =
          ∑ _f : F, cost o (pick o) := by simp [Nat.mul_comm]
      _ ≤ ∑ f : F, cost o f :=
        Finset.sum_le_sum (fun f _ => hp o f)
  refine ⟨pick, hp, orbit_sum_eq_card_mul a k pick (fun o f => h o f (pick o)), ?_⟩
  simpa only [Nat.mul_left_comm (Fintype.card F) outMultiplicity] using
    Nat.mul_le_mul_left outMultiplicity hb

end Asterion

#print axioms Asterion.orbit_sum_eq_card_mul
#print axioms Asterion.exists_budgeted_orbit_selector
