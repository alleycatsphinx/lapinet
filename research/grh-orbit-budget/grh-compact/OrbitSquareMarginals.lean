import OrbitSquareInput
import OrbitFibers

/-! Character transformation of the coefficient of each actual input
certificate fiber. The only input symmetry is the original GridMove hQ
and IsTidy equivariance. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

theorem square_fiber_character {p Q U v r R : Node}
    {T N I : Type} [Fintype T] [Fintype N] [Fintype I]
    (τ : N ≃ D.NodeIndex U)
    (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q)
    (ρ : D.NodeIndex r ⊕ T ≃ D.NodeIndex R)
    (ε : D.NodeIndex p ⊕ D.NodeIndex r ≃ D.NodeIndex v ⊕ N)
    (hQ : ∀ g, @IsAdmissibleFamily _ D ϑ g →
      g R = blockInlGL ρ (g r) ∧ ∀ k,
      let u := update (update g p k) Q (blockInlGL σ k)
      IsAdmissibleFamily u ∧ u p = k)
    (w : Finset (Node × Node)) (hU : U ∉ [p,Q]) (hv : v ∉ [p,Q])
    (hw : ∀ e ∈ w, e.1 ∉ [p,Q] ∧ e.2 ∉ [p,Q])
    (hne : U ≠ v) {C : ℕ} {Λ : GridDatum ϑ}
    (H : IsBudgetTidy C (insert (p,v) (insert (Q,U) w)) Λ)
    (c : I → ℂ) (s : I → EdgeTuple ϑ)
    (idx : I → SquareInputOrbit (T := T) ϑ w ε ×
      GL (D.NodeIndex p) (gridModulus ϑ).ResRing)
    (hΛ : ∀ f, Λ f = ∑ i, c i * f (s i))
    (hidx : ∀ i, (idx i).1.1 = (fun e : w => s i e.1) ∧
      (idx i).1.2.1 = ((s i (Q,U)).submatrix τ σ).toCols₂ ∧
      fromRows (s i (p,v)) ((s i (Q,U)).submatrix τ σ).toCols₁ =
        (idx i).1.2.2.out.1 * (idx i).2.1)
    (o : SquareInputOrbit (T := T) ϑ w ε)
    (g : GL (D.NodeIndex p) (gridModulus ϑ).ResRing) :
    (∑ i ∈ Asterion.fiberTerms idx (o,1), c i) =
      ((edgeChar ϑ (p,v) * edgeChar ϑ (Q,U))⁻¹) g.1.det *
        ∑ i ∈ Asterion.fiberTerms idx (o,g), c i := by
  classical
  let X := SquareInputOrbit (T := T) ϑ w ε ×
    GL (D.NodeIndex p) (gridModulus ϑ).ResRing
  let coord (z : X) := (z.1.1, z.1.2.1,
    (Asterion.frameOrbitEquiv ε (z.1.2.2,z.2)).1)
  have hinj : Function.Injective coord := by
    intro z z' h
    have h₁ := congrArg Prod.fst h
    have h₂ := congrArg (fun x => x.2.1) h
    change z.1.1 = z'.1.1 at h₁
    change z.1.2.1 = z'.1.2.1 at h₂
    have h₃ := (Asterion.frameOrbitEquiv ε).injective
      (Subtype.ext (congrArg (fun x => x.2.2) h))
    have h₄ := congrArg Prod.fst h₃
    have h₅ := congrArg Prod.snd h₃
    exact Prod.ext (Prod.ext h₁ (Prod.ext h₂ h₄)) h₅
  let f (W : SquareSpectators ϑ w)
      (Y : Matrix (D.NodeIndex v ⊕ N) (D.NodeIndex p) (gridModulus ϑ).ResRing)
      (B : Matrix N T (gridModulus ϑ).ResRing) : ℂ :=
    if (W,B,Y) = coord (o,g) then 1 else 0
  have hr (i : I) : f (fun e : w => s i e.1)
      (fromRows (s i (p,v)) ((s i (Q,U)).submatrix τ σ).toCols₁)
      ((s i (Q,U)).submatrix τ σ).toCols₂ =
      (if idx i = (o,g) then 1 else 0) := by
    rw [← (hidx i).1, ← (hidx i).2.1, (hidx i).2.2]
    change (if coord (idx i) = coord (o,g) then (1 : ℂ) else 0) = _
    simp only [hinj.eq_iff]
  have hl (i : I) : f (fun e : w => s i e.1)
      (fromRows (s i (p,v)) ((s i (Q,U)).submatrix τ σ).toCols₁ * g.1)
      ((s i (Q,U)).submatrix τ σ).toCols₂ =
      (if idx i = (o,1) then 1 else 0) := by
    rw [← (hidx i).1, ← (hidx i).2.1, (hidx i).2.2, Matrix.mul_assoc]
    change (if coord ((idx i).1,(idx i).2*g) = coord (o,g) then (1 : ℂ) else 0) = _
    simp only [hinj.eq_iff]
    have he : ((idx i).1,(idx i).2*g) = (o,g) ↔ idx i = (o,1) := by
      constructor
      · intro h
        have h₁ := congrArg Prod.fst h
        have h₂ := congrArg Prod.snd h
        change (idx i).1 = o at h₁
        change (idx i).2 * g = g at h₂
        apply Prod.ext h₁
        apply mul_right_cancel (b := g)
        simpa using h₂
      · intro h
        rw [h]
        simp
    simp only [he]
  have he := square_projected_equivariant τ σ ρ hQ w hU hv hw hne H g f
  simp only [hΛ, hl, hr] at he
  simpa [Asterion.fiberTerms, Finset.sum_filter, mul_ite] using he

end Data

#print axioms Data.square_fiber_character
