import OrbitSquareProjection
import OrbitFrameIndex
import OrbitSourceSupport

/-! Extract and index the actual GRH input certificate, with spectators
and shear fixed along each frame orbit. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

abbrev SquareInputOrbit (ϑ : D.MFoldTwist) (w : Finset (Node × Node))
    {p v r : Node} {N T : Type} [Fintype N] [Fintype T]
    (ε : D.NodeIndex p ⊕ D.NodeIndex r ≃ D.NodeIndex v ⊕ N) :=
  SquareSpectators ϑ w × Matrix N T (gridModulus ϑ).ResRing ×
    Asterion.FrameOrbit (R := (gridModulus ϑ).ResRing) ε

theorem exists_square_input_index {p Q U v r : Node}
    {T N : Type} [Fintype T] [Fintype N]
    (τ : N ≃ D.NodeIndex U)
    (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q)
    (ε : D.NodeIndex p ⊕ D.NodeIndex r ≃ D.NodeIndex v ⊕ N)
    (w : Finset (Node × Node))
    (hμ : IsMuEdge p v ∨ IsMuEdge Q U)
    {C : ℕ} {Λ : GridDatum ϑ}
    (H : IsShortSumBudget C (insert (p,v) (insert (Q,U) w)) Λ) :
    ∃ m : ℕ, m ≤ C ∧
      ∃ (c : Fin m → ℂ) (s : Fin m → EdgeTuple ϑ)
        (idx : Fin m → SquareInputOrbit (T := T) ϑ w ε ×
          GL (D.NodeIndex p) (gridModulus ϑ).ResRing),
      (∀ i, c i ≠ 0 ∧ IsOfFinOrder (c i) ∧
        LeftInvOnMuEdges (s i) (insert (p,v) (insert (Q,U) w))) ∧
      (∀ f, Λ f = ∑ i, c i * f (s i)) ∧
      ∀ i, (idx i).1.1 = (fun e : w => s i e.1) ∧
        (idx i).1.2.1 = ((s i (Q,U)).submatrix τ σ).toCols₂ ∧
        fromRows (s i (p,v)) ((s i (Q,U)).submatrix τ σ).toCols₁ =
          (idx i).1.2.2.out.1 * (idx i).2.1 := by
  obtain ⟨m, hm, c, s, hc, hΛ⟩ := H.exists_fin_nonzero
  let y (i : Fin m) := fromRows (s i (p,v)) ((s i (Q,U)).submatrix τ σ).toCols₁
  have hcomp (i : Fin m) : ∃ k : GL (D.NodeIndex v ⊕ N) (gridModulus ϑ).ResRing,
      firstCols ε k = y i := by
    apply Asterion.completed_of_leftInv_block ε (Modulus.isValuationPair_resRing _)
    rcases hμ with hp | hQ
    · left
      simpa [y] using (hc i).2.2 (p,v) (by simp) hp
    · right
      have hL := (hc i).2.2 (Q,U) (by simp) hQ
      exact hL.imp' (·.submatrix (σ ∘ .inl) τ)
        (by simp_all [y, entrywise, reindex_equiv τ])
  let yc (i : Fin m) : Asterion.CompletedFrame ε := ⟨y i, hcomp i⟩
  let f (i : Fin m) := (Asterion.frameOrbitEquiv ε).symm (yc i)
  let idx (i : Fin m) : SquareInputOrbit (T := T) ϑ w ε ×
      GL (D.NodeIndex p) (gridModulus ϑ).ResRing :=
    ⟨⟨(fun e : w => s i e.1), ((s i (Q,U)).submatrix τ σ).toCols₂, (f i).1⟩, (f i).2⟩
  refine ⟨m, hm, c, s, idx, hc, hΛ, fun i => ⟨rfl,rfl,?_⟩⟩
  have he := (Asterion.frameOrbitEquiv ε).apply_symm_apply (yc i)
  have hv := congrArg Subtype.val he
  exact hv.symm

end Data

#print axioms Data.exists_square_input_index
