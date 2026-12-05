import New.Exchange.GridMove

/-! Exact output reindexing of the square-move kernel: a quotient frame
and a free shear determine the original two output edge matrices. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function

namespace Asterion
variable {A V N T B U Z Q : Type} [CommRing A]
    [Fintype V] [Fintype N] [Fintype T] [Fintype B]
    [Fintype U] [Fintype Z] [Fintype Q]

def squareOutputEquiv (τ : N ≃ U) (ρ : B ⊕ T ≃ Z) :
    (Matrix B (V ⊕ N) A × Matrix T N A) ≃
      (Matrix Z U A × Matrix B V A) where
  toFun p := ((fromRows p.1.toCols₂ p.2).submatrix ρ.symm τ.symm, p.1.toCols₁)
  invFun m := (fromCols m.2 (m.1.submatrix ρ τ).toRows₁,
    (m.1.submatrix ρ τ).toRows₂)
  left_inv := by
    rintro ⟨x,d⟩
    have h : ((fromRows x.toCols₂ d).submatrix ρ.symm τ.symm).submatrix ρ τ =
        fromRows x.toCols₂ d := by
      ext i j
      simp
    change (fromCols x.toCols₁
      (((fromRows x.toCols₂ d).submatrix ρ.symm τ.symm).submatrix ρ τ).toRows₁,
      (((fromRows x.toCols₂ d).submatrix ρ.symm τ.symm).submatrix ρ τ).toRows₂) = (x,d)
    rw [h]
    simp [Matrix.fromCols_toCols]
  right_inv := by
    rintro ⟨m,v⟩
    change ((fromRows (fromCols v (m.submatrix ρ τ).toRows₁).toCols₂
      (m.submatrix ρ τ).toRows₂).submatrix ρ.symm τ.symm,
      (fromCols v (m.submatrix ρ τ).toRows₁).toCols₁) = (m,v)
    simp only [Matrix.toCols₂_fromCols, Matrix.toCols₁_fromCols, Matrix.fromRows_toRows]
    congr 1
    ext i j
    simp

theorem squareOutput_frame (τ : N ≃ U) (ρ : B ⊕ T ≃ Z)
    (x : Matrix B (V ⊕ N) A) (d : Matrix T N A) :
    ((squareOutputEquiv τ ρ (x,d)).2).fromCols
      (((squareOutputEquiv τ ρ (x,d)).1).submatrix ρ τ).toRows₁ = x := by
  exact congrArg Prod.fst ((squareOutputEquiv τ ρ).left_inv (x,d))

theorem squareOutput_shear (τ : N ≃ U) (ρ : B ⊕ T ≃ Z)
    (x : Matrix B (V ⊕ N) A) (d : Matrix T N A) :
    (((squareOutputEquiv τ ρ (x,d)).1).submatrix ρ τ).toRows₂ = d := by
  exact congrArg Prod.snd ((squareOutputEquiv τ ρ).left_inv (x,d))

theorem squareOutput_phase {P : Type} [Fintype P]
    (τ : N ≃ U) (ρ : B ⊕ T ≃ Z) (σ : P ⊕ T ≃ Q)
    (x : Matrix B (V ⊕ N) A) (d : Matrix T N A)
    (S : Matrix U Q A) :
    (((squareOutputEquiv τ ρ (x,d)).1 * S).submatrix
      (ρ ∘ Sum.inr) (σ ∘ Sum.inr)).trace =
        (d * (S.submatrix τ σ).toCols₂).trace := by
  rw [← Matrix.submatrix_mul_equiv _ S (ρ ∘ Sum.inr) τ (σ ∘ Sum.inr)]
  change (((((squareOutputEquiv τ ρ (x,d)).1).submatrix ρ τ).toRows₂) *
      (S.submatrix τ σ).toCols₂).trace = _
  rw [squareOutput_shear]

end Asterion

#print axioms Asterion.squareOutput_frame
#print axioms Asterion.squareOutput_shear
#print axioms Asterion.squareOutput_phase
