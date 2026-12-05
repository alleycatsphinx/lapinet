import OrbitSourceBudget

/-! Exact cancellation of ordinary-square frame volumes on the triangular route. -/
open BigOperators Finset Fintype Matrix

namespace Asterion

theorem triangle_gauge_balance (f : ℕ → ℕ → ℕ) (m : ℕ) :
    (∏ j ∈ Finset.range m, ∏ i ∈ Finset.range j, f i j) *
      (∏ i ∈ Finset.range m, f i m) =
    (∏ j ∈ Finset.range m, ∏ i ∈ Finset.range j, f (i+1) (j+1)) *
      (∏ j ∈ Finset.range m, f 0 (j+1)) := by
  calc
    _ = ∏ j ∈ Finset.range (m+1), ∏ i ∈ Finset.range j, f i j :=
      (Finset.prod_range_succ (fun j => ∏ i ∈ Finset.range j, f i j) m).symm
    _ = ∏ j ∈ Finset.range m, ∏ i ∈ Finset.range (j+1), f i (j+1) := by
      rw [Finset.prod_range_succ']
      simp
    _ = ∏ j ∈ Finset.range m, (∏ i ∈ Finset.range j, f (i+1) (j+1)) * f 0 (j+1) := by
      apply Finset.prod_congr rfl
      intro j _
      exact Finset.prod_range_succ' (fun i => f i (j+1)) j
    _ = _ := Finset.prod_mul_distrib

theorem triangle_gauge_boundary (f : ℕ → ℕ → ℕ) (m : ℕ)
    (hf : 0 < f 0 (m+1)) :
    (∏ j ∈ Finset.range (m+1), ∏ i ∈ Finset.range j, f i j) *
      (∏ i ∈ Finset.range m, f (i+1) (m+1)) =
    (∏ j ∈ Finset.range (m+1), ∏ i ∈ Finset.range j, f (i+1) (j+1)) *
      (∏ j ∈ Finset.range m, f 0 (j+1)) := by
  have h := triangle_gauge_balance f (m+1)
  rw [Finset.prod_range_succ' (fun i => f i (m+1)) m,
    Finset.prod_range_succ (fun j => f 0 (j+1)) m] at h
  exact mul_right_cancel₀ (Nat.ne_of_gt hf) (by simpa only [mul_assoc] using h)

theorem diagonal_gauge_balance (g : ℕ → ℕ) (m : ℕ) :
    (∏ j ∈ Finset.range m, g j) * g m =
      (∏ j ∈ Finset.range m, g (j+1)) * g 0 := by
  rw [← Finset.prod_range_succ, Finset.prod_range_succ']

end Asterion

namespace Data

theorem gaugeCard_le_tupleBound {P} {D : Data P} (ϑ : D.MFoldTwist)
    (p : Node) (h : p.2 ≤ (D.m,D.m)) :
    Fintype.card (GL (D.NodeIndex p) (gridModulus ϑ).ResRing) ≤ tupleBound ϑ := by
  apply le_trans _ (card_matrix_le_tupleBound (ϑ := ϑ) h h)
  exact Fintype.card_le_of_injective (fun g : GL (D.NodeIndex p) (gridModulus ϑ).ResRing => g.1)
    Units.val_injective

end Data

#print axioms Asterion.triangle_gauge_balance
#print axioms Asterion.triangle_gauge_boundary
#print axioms Asterion.diagonal_gauge_balance
#print axioms Data.gaugeCard_le_tupleBound
