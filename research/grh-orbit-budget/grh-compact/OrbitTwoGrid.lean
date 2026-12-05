import OrbitRouteVolume
import OrbitRouteProduct

/-! Two-grid route accounting with paired diagonal frame counted once. -/
open BigOperators Finset

namespace Asterion

def stageSource (f : Bool → ℕ → ℕ → ℕ) (j : ℕ) :=
  (∏ i ∈ Finset.range j, f false i j) *
  (∏ i ∈ Finset.range j, f true i j) * f false j j

def stageTarget (f : Bool → ℕ → ℕ → ℕ) (j : ℕ) :=
  (∏ i ∈ Finset.range j, f false (i+1) (j+1)) *
  (∏ i ∈ Finset.range j, f true (i+1) (j+1)) * f false (j+1) (j+1)

def initialVolume (f : Bool → ℕ → ℕ → ℕ) (k : ℕ) :=
  (∏ j ∈ Finset.range k, f false 0 (j+1)) *
  (∏ j ∈ Finset.range k, f true 0 (j+1)) * f false 0 0

def finalVolume (f : Bool → ℕ → ℕ → ℕ) (k : ℕ) :=
  (∏ i ∈ Finset.range k, f false (i+1) (k+1)) *
  (∏ i ∈ Finset.range k, f true (i+1) (k+1)) * f false (k+1) (k+1)

theorem two_grid_balance (f : Bool → ℕ → ℕ → ℕ) (k : ℕ)
    (hf : ∀ z i j, 0 < f z i j) :
    (∏ j ∈ Finset.range (k+1), stageSource f j) * finalVolume f k =
    (∏ j ∈ Finset.range (k+1), stageTarget f j) * initialVolume f k := by
  have h₀ := triangle_gauge_boundary (f false) k (hf false 0 (k+1))
  have h₁ := triangle_gauge_boundary (f true) k (hf true 0 (k+1))
  have hd := diagonal_gauge_balance (fun j => f false j j) (k+1)
  unfold stageSource stageTarget initialVolume finalVolume
  simp only [Finset.prod_mul_distrib]
  calc
    _ = ((∏ j ∈ Finset.range (k+1), ∏ i ∈ Finset.range j, f false i j) *
          (∏ i ∈ Finset.range k, f false (i+1) (k+1))) *
        ((∏ j ∈ Finset.range (k+1), ∏ i ∈ Finset.range j, f true i j) *
          (∏ i ∈ Finset.range k, f true (i+1) (k+1))) *
        ((∏ j ∈ Finset.range (k+1), f false j j) * f false (k+1) (k+1)) := by ring
    _ = _ := by rw [h₀, h₁, hd]; ring

theorem two_grid_budget (f : Bool → ℕ → ℕ → ℕ) (Q C : ℕ → ℕ) (k : ℕ)
    (hf : ∀ z i j, 0 < f z i j)
    (hstep : ∀ j < k+1, stageSource f j * C (j+1) ≤ stageTarget f j * Q j * C j) :
    initialVolume f k * C (k+1) ≤
      finalVolume f k * (∏ j ∈ Finset.range (k+1), Q j) * C 0 := by
  apply budget_of_balance _ _ _ _ _ _ _ _ (two_grid_balance f k hf)
    (product_budget_chain (stageSource f) (stageTarget f) Q C (k+1) hstep)
  apply Finset.prod_pos
  intro j _
  unfold stageSource
  exact Nat.mul_pos (Nat.mul_pos (Finset.prod_pos fun i _ => hf false i j)
    (Finset.prod_pos fun i _ => hf true i j)) (hf false j j)

end Asterion

#print axioms Asterion.two_grid_balance
#print axioms Asterion.two_grid_budget
