import New.Exchange.SquareLawFourier

/-! Admissibility of every nonzero complementary-frame kernel term,
not just the terms selected by the original representative function. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Asterion
variable {R a b N n : Type} [CommRing R] [Fintype R]
    [Fintype a] [Fintype b] [Fintype N] [Fintype n]
    (χ : MulChar R ℂ) (e : b ⊕ a ≃ N ⊕ n)

theorem graphKernel_transfers_leftInv
    (x : Matrix a (N ⊕ n) R) (y : Matrix (N ⊕ n) b R)
    (hn : graphKernel χ e x y ≠ 0) :
    (HasLeftInv y.toRows₁ → HasLeftInv x.toCols₂) ∧
    (HasLeftInv y.toRows₂ → HasLeftInv x.toCols₁) := by
  obtain ⟨k, hk⟩ := exists_eq_of_graphKernel_ne_zero χ e x y hn
  have hx : invLastRows e k = x := congrArg Prod.fst hk
  have hy : firstCols e k = y := congrArg Prod.snd hk
  subst x
  subst y
  have Y s h : HasLeftInv _ := ⟨_, (submatrix_id_mul_right ..).trans (nonsing_inv_mul _
    (.of_mul_eq_one _ (det_fromRows_invLastRows e k s ▸ congr(Matrix.det $h).trans det_one)))⟩
  refine ⟨fun ⟨L, h⟩ ↦ (Y (L.fromCols 0) ?_).imp' toBlocks₂₂ ?_,
    fun ⟨L, h⟩ ↦ (Y (fromCols 0 L) ?_).imp' toBlocks₁₂ ?_⟩
  all_goals simp_all [← ext_iff, Matrix.mul_apply, dotProduct, toBlocks₁₂, toBlocks₂₂]

theorem completed_of_leftInv_block (val : @IsValuationPair R _ ⊤)
    (y : Matrix (N ⊕ n) b R)
    (hy : HasLeftInv y.toRows₁ ∨ HasLeftInv y.toRows₂) :
    ∃ k : GL (N ⊕ n) R, firstCols e k = y := by
  obtain ⟨j, _, hj⟩ := (val.exists_firstCols_iff (y := y) e).2
    (by refine ⟨?_, hy.elim (.imp' (·.fromCols 0) ?_) (.imp' (fromCols 0) ?_)⟩ <;>
        simp [IsIntMatrix, ← ext_iff, Matrix.mul_apply, dotProduct])
  exact ⟨j, hj.symm⟩

end Asterion

#print axioms Asterion.graphKernel_transfers_leftInv
#print axioms Asterion.completed_of_leftInv_block
