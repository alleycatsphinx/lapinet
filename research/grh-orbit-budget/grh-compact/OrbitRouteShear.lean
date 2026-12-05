import OrbitSourceBudget

/-! Actual diagonal shear ranks from the two-grid route. -/
open BigOperators Finset Fintype Matrix
namespace Asterion

theorem sum_diagonal_rank (r t m : ℕ) :
    (∑ j ∈ Finset.range m, (r + (j+1)*t + j*t)) =
      m*r + m*m*t := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, ih]
    ring

theorem source_diagonal_rank_sum {P} (D : Data P) (m : ℕ) :
    (∑ j ∈ Finset.range m, Fintype.card (D.GridIndex false (j+1) j)) =
      m*D.r + m*m*D.t := by
  simp only [Data.card_gridIndex, Bool.toNat_false, Nat.add_zero, Nat.sub_zero]
  exact sum_diagonal_rank D.r D.t m

end Asterion

#print axioms Asterion.sum_diagonal_rank
#print axioms Asterion.source_diagonal_rank_sum
