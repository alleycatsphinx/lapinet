import OrbitSquareAdmissible
import OrbitSourceKernel

/-! Exact finite-witness budget for the unnormalized G(1) exchange. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

theorem square_move_budget {p Q U v r R : Node}
    {T N : Type} [Fintype T] [Fintype N]
    (τ : N ≃ D.NodeIndex U)
    (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q)
    (ρ : D.NodeIndex r ⊕ T ≃ D.NodeIndex R)
    (ε : D.NodeIndex p ⊕ D.NodeIndex r ≃ D.NodeIndex v ⊕ N)
    (ψ : AddChar (gridModulus ϑ).ResRing ℂ)
    (hQ : ∀ g, @IsAdmissibleFamily _ D ϑ g →
      g R = blockInlGL ρ (g r) ∧ ∀ k,
      let u := update (update g p k) Q (blockInlGL σ k)
      IsAdmissibleFamily u ∧ u p = k)
    (w : Finset (Node × Node)) (uv : U ≠ v)
    (μ : IsMuEdge Q U ∧ ¬IsMuEdge U R ∨ IsMuEdge p v ∧ ¬IsMuEdge v r)
    (hU : U ∉ [p,Q]) (hv : v ∉ [p,Q])
    (hw : ∀ e ∈ w, e.1 ∉ [p,Q] ∧ e.2 ∉ [p,Q,R,r])
    {C : ℕ} {Λ : GridDatum ϑ}
    (H : IsBudgetTidy C (insert (p,v) (insert (Q,U) w)) Λ) :
    let χ := (edgeChar ϑ (p,v) * edgeChar ϑ (Q,U))⁻¹
    let G := Λ.bind (fun S (M : Matrix (D.NodeIndex R) (D.NodeIndex U) (gridModulus ϑ).ResRing × Matrix (D.NodeIndex r) (D.NodeIndex v) (gridModulus ϑ).ResRing) =>
      graphKernel χ ε (M.2.fromCols (M.1.submatrix ρ τ).toRows₁)
        (fromRows (S (p,v)) ((S (Q,U)).submatrix τ σ).toCols₁) *
      ψ ((M.1 * S (Q,U)).submatrix (ρ ∘ Sum.inr) (σ ∘ Sum.inr)).trace)
      (fun S M => w.piecewise S (update (update 0 (U,R) M.1) (v,r) M.2))
    ∃ C' : ℕ, Fintype.card (GL (D.NodeIndex p) (gridModulus ϑ).ResRing) * C' ≤
      Fintype.card (GL (D.NodeIndex r) (gridModulus ϑ).ResRing ×
        Matrix T N (gridModulus ϑ).ResRing) * C ∧
      IsShortSumBudget C' (insert (U,R) (insert (v,r) w)) G := by
  classical
  dsimp only
  let A := (gridModulus ϑ).ResRing
  let χ := (edgeChar ϑ (p,v) * edgeChar ϑ (Q,U))⁻¹
  have hμ : IsMuEdge p v ∨ IsMuEdge Q U := μ.elim (fun h => Or.inr h.1) (fun h => Or.inl h.1)
  obtain ⟨m, hm, c, s, idx, hc, hΛ, hidx⟩ :=
    exists_square_input_index τ σ ε w hμ H.isShortSum
  let O := SquareInputOrbit (T := T) ϑ w ε
  let F := GL (D.NodeIndex p) A
  let J := GL (D.NodeIndex r) A × Matrix T N A
  let rep (o : O) : GL (D.NodeIndex v ⊕ N) A := Classical.choose o.2.2.out.2
  have hrep (o : O) : firstCols ε (rep o) = o.2.2.out.1 :=
    Classical.choose_spec o.2.2.out.2
  let x (o : O) (j : J) := (Asterion.outputFrameEquiv ε (rep o) j.1).1
  let M (o : O) (j : J) := Asterion.squareOutputEquiv τ ρ (x o j,j.2)
  let K (o : O) (g : F) (j : J) : ℂ :=
    (Fintype.card F : ℂ) * graphKernel χ ε (x o j) (firstCols ε (rep o) * g.1) *
      ψ (j.2 * o.2.1).trace
  let t (o : O) (j : J) : EdgeTuple ϑ :=
    w.piecewise (fun e => if he : e ∈ w then o.1 ⟨e,he⟩ else 0)
      (update (update 0 (U,R) (M o j).1) (v,r) (M o j).2)
  have hy (i : Fin m) :
      fromRows (s i (p,v)) ((s i (Q,U)).submatrix τ σ).toCols₁ =
        firstCols ε (rep (idx i).1) * (idx i).2.1 := by
    rw [hrep]
    exact (hidx i).2.2
  have ht (i : Fin m) (j : J) : t (idx i).1 j =
      w.piecewise (s i) (update (update 0 (U,R) (M (idx i).1 j).1)
        (v,r) (M (idx i).1 j).2) := by
    funext e
    by_cases he : e ∈ w
    · simp [t, Finset.piecewise, he, (hidx i).1]
    · simp [t, Finset.piecewise, he]
  apply exists_shortSumBudget_of_orbit_fibers C _ _ idx c K t
  · simpa using hm
  · intro i _
    exact (hc i).2.1
  · intro o g j hn
    have hne : graphKernel χ ε (x o j) (firstCols ε (rep o)*g.1) ≠ 0 := by
      intro h0
      exact hn (by simp [K,h0])
    exact (Asterion.graphKernel_normalized_finOrder χ ε _ _ hne).mul
      (ψ.toMonoidHom.isOfFinOrder (isMulTorsion_of_finite _))
  · intro i j hn
    rw [ht]
    apply square_output_admissible τ σ ρ ε χ w uv μ hw
    · rw [Asterion.squareOutput_frame, hy]
      intro h0
      exact hn (by simp [K,h0])
    · exact (hc i).2.2
  · intro o f g j
    apply Asterion.normalized_kernel_weighted_const
    intro k
    exact square_fiber_character τ σ ρ ε hQ w hU hv
      (fun e he => ⟨(hw e he).1, fun hn => (hw e he).2 (by simp at hn ⊢; tauto)⟩)
      uv H c s idx hΛ hidx o k
  · intro test
    simp only [GridDatum.bind, LinearMap.comp_apply]
    rw [hΛ]
    simp only [LinearMap.pi_apply, LinearMap.sum_apply, LinearMap.smul_apply,
      LinearMap.proj_apply, smul_eq_mul]
    have hcard : (Fintype.card F : ℂ) ≠ 0 := by
      exact_mod_cast (Fintype.card_ne_zero : Fintype.card F ≠ 0)
    apply (eq_div_iff hcard).2
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro i _
    rw [hy, Asterion.square_kernel_sum_reindexed χ ψ ε τ σ ρ]
    simp only [Finset.mul_sum, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro j _
    rw [ht]
    dsimp only [K,M,x]
    rw [(hidx i).2.1]
    ring

end Data

#print axioms Data.square_move_budget
