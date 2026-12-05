import Mathlib

/-!
The marginal coefficient of a finite-witness functional is its evaluation
on a point indicator. The domain itself need not be finite.
These lemmas isolate the character and free-frame hypotheses of the
source square move, without importing the upstream GRH development.
-/
open scoped BigOperators
namespace Asterion

noncomputable def marginalCoeff {S X : Type*}
    (L : (S → ℂ) → ℂ) (p : S → X) (x : X) : ℂ := by
  classical
  exact L (fun s => if p s = x then 1 else 0)

theorem marginalCoeff_equivariant {S X : Type*}
    (L : (S → ℂ) → ℂ) (p : S → X)
    (u : S → S) (v : X ≃ X) (χ : ℂ)
    (hp : ∀ s, p (u s) = v (p s))
    (hL : ∀ f : S → ℂ, L (fun s => f (u s)) = χ * L f)
    (x : X) :
    marginalCoeff L p x = χ * marginalCoeff L p (v x) := by
  classical
  unfold marginalCoeff
  have h : (fun s : S => if p (u s) = v x then (1 : ℂ) else 0) =
      (fun s : S => if p s = x then (1 : ℂ) else 0) := by
    funext s
    rw [hp s]
    simp
  rw [← h]
  exact hL (fun s => if p s = v x then 1 else 0)

theorem weighted_marginal_invariant {S X : Type*}
    (L : (S → ℂ) → ℂ) (p : S → X)
    (u : S → S) (v : X ≃ X) (χ : ℂ)
    (hp : ∀ s, p (u s) = v (p s))
    (hL : ∀ f : S → ℂ, L (fun s => f (u s)) = χ * L f)
    (k : X → ℂ) (hk : ∀ x, k (v x) = χ * k x)
    (x : X) :
    k (v x) * marginalCoeff L p (v x) = k x * marginalCoeff L p x := by
  rw [hk x, marginalCoeff_equivariant L p u v χ hp hL x]
  ring

theorem marginalCoeff_of_witness {S X I : Type*} [Fintype I]
    (L : (S → ℂ) → ℂ) (p : S → X)
    (c : I → ℂ) (s : I → S)
    (hL : ∀ f, L f = ∑ i, c i * f (s i)) (x : X) :
    marginalCoeff L p x =
      ∑ i, c i * @ite ℂ (p (s i) = x) (Classical.propDecidable _) 1 0 := by
  classical
  unfold marginalCoeff
  exact hL _

theorem frame_mul_injective {R N B : Type*} [CommRing R]
    [Fintype N] [Fintype B] [DecidableEq B]
    (y : Matrix N B R) (l : Matrix B N R)
    (hl : l * y = 1) :
    Function.Injective (fun g : Matrix B B R => y * g) := by
  intro g g' h
  have h' := congrArg (fun z : Matrix N B R => l * z) h
  simpa [← Matrix.mul_assoc, hl] using h'

end Asterion

#print axioms Asterion.marginalCoeff_equivariant
#print axioms Asterion.weighted_marginal_invariant
#print axioms Asterion.marginalCoeff_of_witness
#print axioms Asterion.frame_mul_injective
