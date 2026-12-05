import OrbitBudgetChain

/-! Compose local multiplicity inequalities without dividing by gauge volumes. -/
open BigOperators Finset

namespace Asterion

theorem product_budget_chain (A B Q C : ℕ → ℕ) (n : ℕ)
    (hstep : ∀ i < n, A i * C (i+1) ≤ B i * Q i * C i) :
    (∏ i ∈ Finset.range n, A i) * C n ≤
      (∏ i ∈ Finset.range n, B i) * (∏ i ∈ Finset.range n, Q i) * C 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h₁ := ih (fun i hi => hstep i (by omega))
    have h₂ := hstep n (by omega)
    simp only [Finset.prod_range_succ]
    calc
      ((∏ i ∈ Finset.range n, A i) * A n) * C (n+1) =
        (∏ i ∈ Finset.range n, A i) * (A n * C (n+1)) := by ring
      _ ≤ (∏ i ∈ Finset.range n, A i) * (B n * Q n * C n) :=
        Nat.mul_le_mul_left _ h₂
      _ = (B n * Q n) * ((∏ i ∈ Finset.range n, A i) * C n) := by ring
      _ ≤ (B n * Q n) * ((∏ i ∈ Finset.range n, B i) *
          (∏ i ∈ Finset.range n, Q i) * C 0) := Nat.mul_le_mul_left _ h₁
      _ = _ := by ring

theorem budget_of_balance (S T Vi Vo Q Ci Co : ℕ)
    (hS : 0 < S) (hbalance : S * Vo = T * Vi)
    (hbudget : S * Co ≤ T * Q * Ci) :
    Vi * Co ≤ Vo * Q * Ci := by
  apply Nat.le_of_mul_le_mul_left _ hS
  calc
    S * (Vi * Co) = Vi * (S * Co) := by ring
    _ ≤ Vi * (T * Q * Ci) := Nat.mul_le_mul_left _ hbudget
    _ = (T * Vi) * Q * Ci := by ring
    _ = (S * Vo) * Q * Ci := by rw [hbalance]
    _ = S * (Vo * Q * Ci) := by ring

end Asterion

#print axioms Asterion.product_budget_chain
#print axioms Asterion.budget_of_balance
