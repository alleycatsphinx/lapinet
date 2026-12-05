import Mathlib

/-! Normalized finite orbit exchange, with exactly the nonzero-term
conditions used in the original GRH short-sum certificate. -/
open scoped BigOperators
namespace Asterion

theorem exists_normalized_witness_exchange
    {O F J S : Type*} [Fintype O] [Fintype F] [Nonempty F] [Fintype J]
    (cost : O → F → ℕ)
    (c : ∀ o f, Fin (cost o f) → ℂ)
    (k : O → F → J → ℂ)
    (t : O → J → S) (A : S → Prop)
    (hc : ∀ o f i, c o f i ≠ 0 → IsOfFinOrder (c o f i))
    (hk : ∀ o f j, k o f j ≠ 0 → IsOfFinOrder (k o f j))
    (ha : ∀ o f j i, k o f j * c o f i ≠ 0 → A (t o j))
    (h : ∀ o f g j,
      k o f j * (∑ i, c o f i) = k o g j * (∑ i, c o g i)) :
    ∃ pick : O → F,
      Fintype.card F * Fintype.card (Σ o : O, J × Fin (cost o (pick o))) ≤
        Fintype.card J * ∑ o, ∑ f, cost o f ∧
      (∀ o j i, k o (pick o) j * c o (pick o) i ≠ 0 →
        IsOfFinOrder (k o (pick o) j * c o (pick o) i) ∧ A (t o j)) ∧
      ∀ test : S → ℂ,
        (∑ o, ∑ f, ∑ j, k o f j * (∑ i, c o f i) * test (t o j)) /
          (Fintype.card F : ℂ) =
            ∑ o, ∑ j, ∑ i, (k o (pick o) j * c o (pick o) i) * test (t o j) := by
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
  refine ⟨pick, ?_, ?_, ?_⟩
  · rw [Fintype.card_sigma]
    simp only [Fintype.card_prod, Fintype.card_fin, ← Finset.mul_sum]
    simpa only [Nat.mul_left_comm (Fintype.card F) (Fintype.card J)] using
      Nat.mul_le_mul_left (Fintype.card J) hb
  · intro o j i hn
    exact ⟨(hk o (pick o) j (left_ne_zero_of_mul hn)).mul
      (hc o (pick o) i (right_ne_zero_of_mul hn)), ha o (pick o) j i hn⟩
  · intro test
    have hn : (Fintype.card F : ℂ) ≠ 0 := by
      exact_mod_cast (Fintype.card_ne_zero : Fintype.card F ≠ 0)
    apply (div_eq_iff hn).2
    rw [mul_comm _ (Fintype.card F : ℂ), Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro o _
    calc
      (∑ f, ∑ j, k o f j * (∑ i, c o f i) * test (t o j)) =
          ∑ _f : F, ∑ j, k o (pick o) j * (∑ i, c o (pick o) i) * test (t o j) := by
        apply Finset.sum_congr rfl
        intro f _
        apply Finset.sum_congr rfl
        intro j _
        rw [h o f (pick o) j]
      _ = (Fintype.card F : ℂ) *
          ∑ j, ∑ i, (k o (pick o) j * c o (pick o) i) * test (t o j) := by
        simp [nsmul_eq_mul, Finset.mul_sum, Finset.sum_mul]

end Asterion

#print axioms Asterion.exists_normalized_witness_exchange
