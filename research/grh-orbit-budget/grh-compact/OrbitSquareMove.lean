import OrbitSquareBudget

/-! Preserve the original square law's equivariance and period identity.
The only replaced obligation is the short-sum witness estimate. -/
noncomputable section
open BigOperators Finset Fintype Function Matrix MatMul Equiv MulChar IsPartner

namespace Data

set_option maxHeartbeats 2000000 in
theorem IsBudgetTidy.exists_square_move_budget {P} {D : Data P} {ϑ z a b B w} {Λ : GridDatum ϑ} {p v Q U R} r {T J}
  [Fintype T] (τ : D.GridIndex z a b ≃ D.NodeIndex U) (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q) (ρ :
  D.NodeIndex r ⊕ T ≃ D.NodeIndex R) (ψ : AddChar _ ℂ) {χ ε C} {L M : J → _} (q : ∀ i,
  SquareLaw χ ε C (L i) (M i)) (hQ : ∀ g, @IsAdmissibleFamily _ D ϑ g →
  g R = blockInlGL ρ (g r) ∧ ∀ k, let u := update (update g p k) Q (blockInlGL σ k)
  IsAdmissibleFamily u ∧ u p = k) (h : U ≠ v ∧ (IsMuEdge Q U ∧ ¬IsMuEdge U R ∨ IsMuEdge p v ∧
  ¬IsMuEdge v r) ∧ (∀ q ∈ [U, R, v, r], q.2 ≤ (D.m, D.m) ∧ q ∉ [p, Q]) ∧ ∀ e ∈ w, e.1 ∉ [p, Q] ∧ e.2
  ∉ [p, Q, R, r]) (H : IsBudgetTidy B (insert (p, v) (insert (Q, U) w)) Λ) (X : χ = (edgeChar ϑ (p, v) *
  edgeChar ϑ (Q, U))⁻¹ ∧ edgeChar ϑ (U, R) = edgeChar ϑ (p, v) ∧ edgeChar ϑ (v, r) = edgeChar ϑ (Q,
  U) := by simp [edgeChar]) : ∃ B' : ℕ, ∃ Φ, Fintype.card (GL (D.NodeIndex p) (gridModulus ϑ).ResRing) * B' ≤
    Fintype.card (GL (D.NodeIndex r) (gridModulus ϑ).ResRing × Matrix T (D.GridIndex z a b) (gridModulus ϑ).ResRing) * B ∧
    IsBudgetTidy B' (insert (U, R) (insert (v, r) w)) Φ ∧ ∀ f : _ →
  _ → J, DependsOn f w → Λ (fun S ↦ let x := (S (Q, U)).submatrix τ σ; ∑ k, ψ (k * x.toCols₂).trace
    * M (f S k) (fromRows (S (p, v)) x.toCols₁)) = C * Φ fun S ↦ let x := (S (U, R)).submatrix ρ τ
  L (f S x.toRows₂) (fromCols (S (v, r)) x.toRows₁) := by
  have hU := (h.2.2.1 U (by simp)).2
  have hv := (h.2.2.1 v (by simp)).2
  obtain ⟨B', hB', hbudget⟩ := square_move_budget τ σ ρ ε ψ hQ w h.1 h.2.1 hU hv h.2.2.2 H
  obtain ⟨⟨uv, μ, bQ, hw⟩, ⟨_, W, c, s, -, hc, hΛ⟩, d, d₁, d₄⟩ := h, H.2,
    exists_partner_kernel χ ε (Modulus.isValuationPair_resRing _)
  simp [-Prod.forall, LeftInvOnMuEdges] at hw hQ hc bQ
  let y (S : EdgeTuple ϑ) := fromRows (S (p, v)) ((S (Q, U)).submatrix τ σ).toCols₁
  let t S (M : _ × _) : EdgeTuple ϑ := w.piecewise S (update (update 0 (U, R) M.1) (v, r) M.2)
  let G (d : _ → ℂ) := Λ.bind (fun S M ↦ d (y S) * graphKernel χ ε (M.2.fromCols (M.1.submatrix ρ
    τ).toRows₁) (y S) * ψ ((M.1 * S (Q, U)).submatrix (ρ ∘ .inr) (σ ∘ .inr)).trace) t
  have I g (hg : IsAdmissibleFamily g) (k : GL (D.NodeIndex p) (gridModulus ϑ).ResRing) d f :
    G (d <| (blockGL (g v, reindexGL τ.symm (g U)))⁻¹.1 * · * k.1) (f <| tupleAction g ·) =
    edgeCharProd g (insert (U, R) (insert (v, r) w)) * G d f := by
    erw [(?_ : edgeCharProd .. = _ / _ * _), mul_assoc, ← H.1 _ ((hQ g hg).2 k).1]
    simp [G, hΛ, mul_sum, graphKernel_equivariant χ ε (blockGL (g v, reindexGL τ.symm (g U))) (g r)
      k _ (y (s _)), W.sum_comm, mul_assoc, mul_left_comm _ (_ / _), -coe_units_inv]
    rw [eq_comm, ← ((injective_gl_inv_mul_mul (g R) (g U)).prodMap
      (injective_gl_inv_mul_mul (g r) (g v))).bijective_of_finite.sum_comp]
    congr! 9 <;> simp [y, t, tupleAction, *, entrywise, ← Matrix.mul_assoc, ← map_inv,
      reindex_equiv σ, reindex_equiv ρ, reindex_equiv τ]
    ext1; simp [piecewise, update]
    split_ifs <;> subst_vars <;> simp [tupleAction, *, ← map_inv]
    simp +contextual [edgeCharProd, mt (hw _), *, MulChar.inv_apply_eq_inv', uv.symm]
    field [MulChar.apply_eq_zero_iff]
  have l S : HasLeftInv (S (Q, U)) → HasLeftInv (y S).toRows₂ := .imp' (·.submatrix (σ ∘ .inl) τ)
    (by simp_all [y, entrywise, reindex_equiv τ])
  have hG : IsShortSumBudget B' (insert (U,R) (insert (v,r) w)) (G 1) := by
    simpa [G, y, t, X.1] using hbudget
  refine ⟨B', G 1, hB', ⟨(I · · 1 1), hG⟩, fun f hL ↦ ?_⟩
  erw [hΛ, hΛ, mul_sum]; congr with i
  exact (or_not.imp_right (hc i)).elim (by simp [·]) fun ⟨_, m', m, _⟩ ↦ .trans congr(_ * ∑ k, _ *
    $(d₄ _ _ _ (q _) (y _) (μ.symm.imp (m' ·.1) (l _ <| m ·.1)))) (by
    simp [@hL (w.piecewise _ _) _ fun _ ↦ (ite_eq_left ·), t, uv, mt (hw _), sum_prod_type,
      reindex_equiv
      (reindex ρ τ), sum_eq_sum_fromRows, mul_comm (graphKernel ..), sum_eq_sum_fromCols, mul_sum,
      @sum_comm (Matrix T ..), mul_left_comm C, mul_assoc, trace, Matrix.mul_apply, reindex_equiv τ])

end Data

#print axioms Data.IsBudgetTidy.exists_square_move_budget
