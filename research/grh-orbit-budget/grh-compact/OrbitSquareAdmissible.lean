import OrbitSquareMarginals
import OrbitSquareKernelSum
import OrbitFiberAssembly

noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

theorem square_output_admissible {p Q U v r R : Node}
    {T N : Type} [Fintype T] [Fintype N]
    (τ : N ≃ D.NodeIndex U)
    (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q)
    (ρ : D.NodeIndex r ⊕ T ≃ D.NodeIndex R)
    (ε : D.NodeIndex p ⊕ D.NodeIndex r ≃ D.NodeIndex v ⊕ N)
    (χ : MulChar (gridModulus ϑ).ResRing ℂ)
    (w : Finset (Node × Node)) (uv : U ≠ v)
    (μ : IsMuEdge Q U ∧ ¬IsMuEdge U R ∨ IsMuEdge p v ∧ ¬IsMuEdge v r)
    (hw : ∀ e ∈ w, e.1 ∉ [p,Q] ∧ e.2 ∉ [p,Q,R,r])
    (S : EdgeTuple ϑ)
    (M : Matrix (D.NodeIndex R) (D.NodeIndex U) (gridModulus ϑ).ResRing ×
      Matrix (D.NodeIndex r) (D.NodeIndex v) (gridModulus ϑ).ResRing)
    (hn : graphKernel χ ε (M.2.fromCols (M.1.submatrix ρ τ).toRows₁)
      (fromRows (S (p,v)) ((S (Q,U)).submatrix τ σ).toCols₁) ≠ 0)
    (hm : LeftInvOnMuEdges S (insert (p,v) (insert (Q,U) w))) :
    LeftInvOnMuEdges (w.piecewise S (update (update 0 (U,R) M.1) (v,r) M.2))
      (insert (U,R) (insert (v,r) w)) := by
  classical
  let y := fromRows (S (p,v)) ((S (Q,U)).submatrix τ σ).toCols₁
  have l : HasLeftInv (S (Q,U)) → HasLeftInv y.toRows₂ := .imp' (·.submatrix (σ ∘ .inl) τ)
    (by simp_all [y, entrywise, reindex_equiv τ])
  obtain ⟨e',e⟩ := Asterion.graphKernel_transfers_leftInv χ ε _ _ hn
  simp +contextual [uv, mt (hw _), -Prod.forall, LeftInvOnMuEdges] at hm ⊢
  exact ⟨fun _ ↦ (e' (hm.1 (by lia))).imp' (·.fromCols 0 |>.submatrix τ.symm ρ.symm)
    (by simp [entrywise, reindex_equiv ρ,reindex_equiv τ]),
    fun _ ↦ e (l (hm.2.1 (by lia))), hm.2.2⟩

end Data

#print axioms Data.square_output_admissible
