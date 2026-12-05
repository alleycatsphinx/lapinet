import New.Exchange.GridMove

/-! Source-level action on the two column blocks: the first carries the
incoming frame gauge, and the second (the shear) is unchanged. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function

namespace Asterion
variable {R a b n m : Type} [CommRing R] [Fintype a] [Fintype b]
    [Fintype n] (e : b ⊕ a ≃ n)

theorem blockInlGL_restricted (k : GL b R) :
    (blockInlGL e k).1.submatrix e e =
      fromBlocks k.1 0 0 (1 : Matrix a a R) := by
  ext i j
  cases i <;> cases j <;>
    simp [blockInlGL]

theorem source_columns_gauge (A : Matrix m n R) (k : GL b R) :
    (A * (blockInlGL e k).1).submatrix id e =
      fromCols ((A.submatrix id e).toCols₁ * k.1)
        ((A.submatrix id e).toCols₂) := by
  rw [← Matrix.submatrix_mul_equiv A (blockInlGL e k).1 id e e,
    blockInlGL_restricted]
  conv_lhs => rw [← (A.submatrix id e).fromCols_toCols]
  rw [Matrix.fromCols_mul_fromBlocks]
  simp

theorem source_columns_gauge_first (A : Matrix m n R) (k : GL b R) :
    ((A * (blockInlGL e k).1).submatrix id e).toCols₁ =
      (A.submatrix id e).toCols₁ * k.1 := by
  rw [source_columns_gauge]
  simp

theorem source_columns_gauge_shear (A : Matrix m n R) (k : GL b R) :
    ((A * (blockInlGL e k).1).submatrix id e).toCols₂ =
      (A.submatrix id e).toCols₂ := by
  rw [source_columns_gauge]
  simp

theorem source_columns_gauge_reindex {m' : Type} (u : m' → m)
    (A : Matrix m n R) (k : GL b R) :
    (A * (blockInlGL e k).1).submatrix u e =
      fromCols ((A.submatrix u e).toCols₁ * k.1)
        ((A.submatrix u e).toCols₂) := by
  rw [← Matrix.submatrix_mul_equiv A (blockInlGL e k).1 u e e,
    blockInlGL_restricted]
  conv_lhs => rw [← (A.submatrix u e).fromCols_toCols]
  rw [Matrix.fromCols_mul_fromBlocks]
  simp

end Asterion

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

-- This is the exact pair of frame and shear coordinates in exists_square_move.
theorem square_gauge_coordinates {p Q U v : Node} {T N : Type}
    [Fintype T] [Fintype N]
    (τ : N ≃ D.NodeIndex U) (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q)
    (k : GL (D.NodeIndex p) (gridModulus ϑ).ResRing)
    (g : ∀ q, GL (D.NodeIndex q) (gridModulus ϑ).ResRing)
    (hp : g p = k) (hQ : g Q = blockInlGL σ k)
    (hU : g U = 1) (hv : g v = 1) (S : EdgeTuple ϑ) :
    fromRows (tupleAction g S (p,v))
      ((tupleAction g S (Q,U)).submatrix τ σ).toCols₁ =
        fromRows (S (p,v)) ((S (Q,U)).submatrix τ σ).toCols₁ * k.1 ∧
    ((tupleAction g S (Q,U)).submatrix τ σ).toCols₂ =
      ((S (Q,U)).submatrix τ σ).toCols₂ := by
  have h₁ : tupleAction g S (p,v) = S (p,v) * k.1 := by
    simp [tupleAction, hv, hp]
  have h₂ : tupleAction g S (Q,U) = S (Q,U) * (blockInlGL σ k).1 := by
    simp [tupleAction, hU, hQ]
  rw [h₁, h₂, Asterion.source_columns_gauge_reindex σ τ]
  simp [Matrix.fromRows_mul]

theorem square_gauge_spectators (w : Finset (Node × Node))
    (g : ∀ q, GL (D.NodeIndex q) (gridModulus ϑ).ResRing)
    (hg : ∀ e ∈ w, g e.1 = 1 ∧ g e.2 = 1)
    (S : EdgeTuple ϑ) :
    ∀ e ∈ w, tupleAction g S e = S e := by
  intro e he
  simp [tupleAction, (hg e he).1, (hg e he).2]

-- Obtain precisely the gauge family used in the source proof, including
-- the case p = Q. The source's hQ hypothesis supplies the value at p.
theorem square_gauge_family_exists {p Q U v r R : Node}
    {T : Type} [Fintype T]
    (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q)
    (ρ : D.NodeIndex r ⊕ T ≃ D.NodeIndex R)
    (hQ : ∀ g, @IsAdmissibleFamily _ D ϑ g →
      g R = blockInlGL ρ (g r) ∧ ∀ k,
      let u := update (update g p k) Q (blockInlGL σ k)
      IsAdmissibleFamily u ∧ u p = k)
    (k : GL (D.NodeIndex p) (gridModulus ϑ).ResRing)
    (w : Finset (Node × Node))
    (hU : U ∉ [p,Q]) (hv : v ∉ [p,Q])
    (hw : ∀ e ∈ w, e.1 ∉ [p,Q] ∧ e.2 ∉ [p,Q]) :
    ∃ g : ∀ q, GL (D.NodeIndex q) (gridModulus ϑ).ResRing,
      IsAdmissibleFamily g ∧ g p = k ∧ g Q = blockInlGL σ k ∧
      g U = 1 ∧ g v = 1 ∧ ∀ e ∈ w, g e.1 = 1 ∧ g e.2 = 1 := by
  let g := update (update (1 : ∀ q : Node,
    GL (D.NodeIndex q) (gridModulus ϑ).ResRing) p k) Q (blockInlGL σ k)
  have hu : IsAdmissibleFamily g ∧ g p = k :=
    (hQ 1 (by simp [IsAdmissibleFamily])).2 k
  have hid (q : Node) (hq : q ∉ [p,Q]) : g q = 1 := by
    have hqp : q ≠ p := fun h => hq (by simp [h])
    have hqQ : q ≠ Q := fun h => hq (by simp [h])
    simp [g, hqp, hqQ]
  exact ⟨g, hu.1, hu.2, by simp [g], hid U hU, hid v hv,
    fun e he => ⟨hid e.1 (hw e he).1, hid e.2 (hw e he).2⟩⟩

end Data

#print axioms Asterion.blockInlGL_restricted
#print axioms Asterion.source_columns_gauge
#print axioms Asterion.source_columns_gauge_first
#print axioms Asterion.source_columns_gauge_shear
#print axioms Asterion.source_columns_gauge_reindex
#print axioms Data.square_gauge_coordinates
#print axioms Data.square_gauge_spectators
#print axioms Data.square_gauge_family_exists
