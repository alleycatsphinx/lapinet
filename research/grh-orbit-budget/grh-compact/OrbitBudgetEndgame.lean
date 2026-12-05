import OrbitBudgetChain

/-! Arithmetic endgame for the multiplicative witness budget. The hypotheses
are intentionally separate from the as-yet unverified source path accounting. -/
open BigOperators Finset
namespace Asterion

theorem telescope_budget_pow (V C Q : ℕ → ℕ) (n B a b c : ℕ)
    (hV : ∀ i ≤ n, 0 < V i)
    (hstep : ∀ i < n, V i * C (i+1) ≤ V (i+1) * Q i * C i)
    (hstart : C 0 ≤ B^a) (hfinal : V n ≤ B^b)
    (hprod : (∏ i ∈ Finset.range n, Q i) ≤ B^c) :
    C n ≤ B^(a+b+c) := by
  calc
    C n = 1 * C n := by simp
    _ ≤ V 0 * C n := Nat.mul_le_mul_right _ (hV 0 (Nat.zero_le n))
    _ ≤ V n * (∏ i ∈ Finset.range n, Q i) * C 0 :=
      telescope_budget V C Q n hV hstep
    _ ≤ B^b * B^c * B^a := Nat.mul_le_mul (Nat.mul_le_mul hfinal hprod) hstart
    _ = B^(a+b+c) := by rw [← pow_add, ← pow_add]; congr 1; omega

theorem route_budget_linear (V C Q : ℕ → ℕ) (n B m : ℕ)
    (hm : 0 < m)
    (hV : ∀ i ≤ n, 0 < V i)
    (hstep : ∀ i < n, V i * C (i+1) ≤ V (i+1) * Q i * C i)
    (hstart : C 0 ≤ B^(4*m)) (hfinal : V n ≤ B^(2*m-1))
    (hprod : (∏ i ∈ Finset.range n, Q i) ≤ B^m) :
    C n ≤ B^(7*m-1) := by
  have h := telescope_budget_pow V C Q n B (4*m) (2*m-1) m hV hstep hstart hfinal hprod
  rwa [show 4*m + (2*m-1) + m = 7*m-1 by omega] at h

end Asterion

#print axioms Asterion.telescope_budget_pow
#print axioms Asterion.route_budget_linear
