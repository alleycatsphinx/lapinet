import OrbitSourceBudget

/-! Telescope integer witness bounds without intermediate division or rounding. -/
open BigOperators Finset
namespace Asterion

theorem telescope_budget (V C Q : ℕ → ℕ) (n : ℕ)
    (hV : ∀ i ≤ n, 0 < V i)
    (hstep : ∀ i < n, V i * C (i+1) ≤ V (i+1) * Q i * C i) :
    V 0 * C n ≤ V n * (∏ i ∈ Finset.range n, Q i) * C 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h₁ := ih (fun i hi => hV i (by omega)) (fun i hi => hstep i (by omega))
    have h₂ := hstep n (by omega)
    rw [Finset.prod_range_succ]
    apply Nat.le_of_mul_le_mul_left _ (hV n (by omega))
    calc
      V n * (V 0 * C (n+1)) = V 0 * (V n * C (n+1)) := by ring
      _ ≤ V 0 * (V (n+1) * Q n * C n) := Nat.mul_le_mul_left _ h₂
      _ = (V (n+1) * Q n) * (V 0 * C n) := by ring
      _ ≤ (V (n+1) * Q n) * (V n * (∏ i ∈ Finset.range n, Q i) * C 0) :=
        Nat.mul_le_mul_left _ h₁
      _ = _ := by ring

end Asterion

#print axioms Asterion.telescope_budget
