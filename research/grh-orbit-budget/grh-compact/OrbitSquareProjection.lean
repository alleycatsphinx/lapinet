import OrbitSourceAction
import OrbitSourceCharacter
import OrbitSourceBudget

/-! Equivariance on exactly the coordinates on which the square-move
kernel depends, under the original admissible-family update hypothesis. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

abbrev SquareSpectators (ϑ : D.MFoldTwist) (w : Finset (Node × Node)) :=
  ∀ e : w, Matrix (D.NodeIndex e.1.2) (D.NodeIndex e.1.1)
    (gridModulus ϑ).ResRing

theorem square_projected_equivariant {p Q U v r R : Node}
    {T N : Type} [Fintype T] [Fintype N]
    (τ : N ≃ D.NodeIndex U)
    (σ : D.NodeIndex p ⊕ T ≃ D.NodeIndex Q)
    (ρ : D.NodeIndex r ⊕ T ≃ D.NodeIndex R)
    (hQ : ∀ g, @IsAdmissibleFamily _ D ϑ g →
      g R = blockInlGL ρ (g r) ∧ ∀ k,
      let u := update (update g p k) Q (blockInlGL σ k)
      IsAdmissibleFamily u ∧ u p = k)
    (w : Finset (Node × Node)) (hU : U ∉ [p,Q]) (hv : v ∉ [p,Q])
    (hw : ∀ e ∈ w, e.1 ∉ [p,Q] ∧ e.2 ∉ [p,Q])
    (hne : U ≠ v) {C : ℕ} {Λ : GridDatum ϑ}
    (H : IsBudgetTidy C (insert (p,v) (insert (Q,U) w)) Λ)
    (k : GL (D.NodeIndex p) (gridModulus ϑ).ResRing)
    (f : SquareSpectators ϑ w →
      Matrix (D.NodeIndex v ⊕ N) (D.NodeIndex p) (gridModulus ϑ).ResRing →
      Matrix N T (gridModulus ϑ).ResRing → ℂ) :
    Λ (fun S => f (fun e : w => S e.1)
      (fromRows (S (p,v)) ((S (Q,U)).submatrix τ σ).toCols₁ * k.1)
      ((S (Q,U)).submatrix τ σ).toCols₂) =
      ((edgeChar ϑ (p,v) * edgeChar ϑ (Q,U))⁻¹) k.1.det *
      Λ (fun S => f (fun e : w => S e.1)
        (fromRows (S (p,v)) ((S (Q,U)).submatrix τ σ).toCols₁)
        ((S (Q,U)).submatrix τ σ).toCols₂) := by
  obtain ⟨g, hg, hp, hQg, hUg, hvg, hwg⟩ :=
    square_gauge_family_exists σ ρ hQ k w hU hv hw
  have h₁ : (p,v) ∉ w := fun he => (hw _ he).1 (by simp)
  have h₂ : (Q,U) ∉ w := fun he => (hw _ he).1 (by simp)
  let test : EdgeTuple ϑ → ℂ := fun S => f (fun e : w => S e.1)
    (fromRows (S (p,v)) ((S (Q,U)).submatrix τ σ).toCols₁)
    ((S (Q,U)).submatrix τ σ).toCols₂
  have he : (fun S => test (tupleAction g S)) =
      (fun S => f (fun e : w => S e.1)
        (fromRows (S (p,v)) ((S (Q,U)).submatrix τ σ).toCols₁ * k.1)
        ((S (Q,U)).submatrix τ σ).toCols₂) := by
    funext S
    change f (fun e : w => tupleAction g S e.1)
      (fromRows (tupleAction g S (p,v))
        ((tupleAction g S (Q,U)).submatrix τ σ).toCols₁)
      ((tupleAction g S (Q,U)).submatrix τ σ).toCols₂ = _
    have hs : (fun e : w => tupleAction g S e.1) = (fun e : w => S e.1) :=
      funext fun e => square_gauge_spectators w g hwg S e.1 e.2
    have hcoords := square_gauge_coordinates τ σ k g hp hQg hUg hvg S
    rw [hs, hcoords.1, hcoords.2]
  rw [← he, H.equivariant g hg test,
    square_gauge_character σ k g hp hQg hUg hvg w hwg hne h₁ h₂]

end Data

#print axioms Data.square_projected_equivariant
