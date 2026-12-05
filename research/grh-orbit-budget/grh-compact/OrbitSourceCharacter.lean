import New.Exchange.GridMove

/-! Determinant character of the incoming node gauge in GridMove. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar

namespace Asterion
variable {R a b n : Type} [CommRing R] [Fintype a] [Fintype b]
    [Fintype n] (e : b ⊕ a ≃ n)

theorem blockInlGL_det (k : GL b R) :
    (blockInlGL e k).det = k.det := by
  apply Units.ext
  change ((blockInlGL e k).1).det = k.1.det
  rw [← Matrix.det_submatrix_equiv_self e ((blockInlGL e k).1)]
  have hh : (blockInlGL e k).1.submatrix e e =
      fromBlocks k.1 0 0 (1 : Matrix a a R) := by
    ext i j
    cases i <;> cases j <;> simp [blockInlGL]
  rw [hh]
  simp

end Asterion

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

theorem square_gauge_character {p Q U v : Node} {T : Type} [Fintype T]
    (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q)
    (k : GL (D.NodeIndex p) (gridModulus ϑ).ResRing)
    (g : ∀ q, GL (D.NodeIndex q) (gridModulus ϑ).ResRing)
    (hp : g p = k) (hQ : g Q = blockInlGL σ k)
    (hU : g U = 1) (hv : g v = 1)
    (w : Finset (Node × Node))
    (hg : ∀ e ∈ w, g e.1 = 1 ∧ g e.2 = 1)
    (hne : U ≠ v) (h₁ : (p,v) ∉ w) (h₂ : (Q,U) ∉ w) :
    edgeCharProd g (insert (p,v) (insert (Q,U) w)) =
      ((edgeChar ϑ (p,v) * edgeChar ϑ (Q,U))⁻¹) k.1.det := by
  have hd : (p,v) ≠ (Q,U) := by
    intro h
    exact hne (congrArg Prod.snd h).symm
  have hw : edgeCharProd g w = 1 := by
    unfold edgeCharProd
    apply Finset.prod_eq_one
    intro e he
    simp [(hg e he).1, (hg e he).2]
  unfold edgeCharProd at hw ⊢
  rw [Finset.prod_insert (by simp [hd, h₁]), Finset.prod_insert h₂, hw]
  simp [hp, hQ, hU, hv, MulChar.inv_apply_eq_inv',
    MulChar.mul_apply, mul_comm]

end Data

#print axioms Asterion.blockInlGL_det
#print axioms Data.square_gauge_character
