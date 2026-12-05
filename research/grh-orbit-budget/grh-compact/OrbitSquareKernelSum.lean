import OrbitKernelReindex
import OrbitSquareOutput

/-! Exact reindexing of the original G(1) kernel sum. No estimate or
approximation is made, and the outgoing labels do not depend on g. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Asterion
variable {A V N T a b U Z Q : Type} [CommRing A] [Fintype A]
    [Fintype V] [Fintype N] [Fintype T] [Fintype a] [Fintype b]
    [Fintype U] [Fintype Z] [Fintype Q]

theorem square_kernel_sum_reindexed
    (χ : MulChar A ℂ) (ψ : AddChar A ℂ)
    (ε : b ⊕ a ≃ V ⊕ N)
    (τ : N ≃ U) (σ : b ⊕ T ≃ Q) (ρ : a ⊕ T ≃ Z)
    (S : Matrix U Q A) (k : GL (V ⊕ N) A) (g : GL b A)
    (test : Matrix Z U A × Matrix a V A → ℂ) :
    (∑ M : Matrix Z U A × Matrix a V A,
      graphKernel χ ε (M.2.fromCols (M.1.submatrix ρ τ).toRows₁)
        (firstCols ε k * g.1) *
      ψ ((M.1 * S).submatrix (ρ ∘ Sum.inr) (σ ∘ Sum.inr)).trace * test M) =
    ∑ j : GL a A × Matrix T N A,
      graphKernel χ ε (outputFrameEquiv ε k j.1).1 (firstCols ε k * g.1) *
        ψ (j.2 * (S.submatrix τ σ).toCols₂).trace *
        test (squareOutputEquiv τ ρ ((outputFrameEquiv ε k j.1).1,j.2)) := by
  classical
  let E := squareOutputEquiv (A := A) (V := V) τ ρ
  let F (M : Matrix Z U A × Matrix a V A) :=
    graphKernel χ ε (M.2.fromCols (M.1.submatrix ρ τ).toRows₁)
      (firstCols ε k * g.1) *
    ψ ((M.1 * S).submatrix (ρ ∘ Sum.inr) (σ ∘ Sum.inr)).trace * test M
  let W (x : Matrix a (V ⊕ N) A) (d : Matrix T N A) :=
    ψ (d * (S.submatrix τ σ).toCols₂).trace * test (E (x,d))
  calc
    (∑ M, F M) = ∑ p : Matrix a (V ⊕ N) A × Matrix T N A, F (E p) :=
      (E.sum_comp F).symm
    _ = ∑ x : Matrix a (V ⊕ N) A,
        ∑ d : Matrix T N A, graphKernel χ ε x (firstCols ε k * g.1) * W x d := by
      rw [Fintype.sum_prod_type]
      apply Finset.sum_congr rfl
      intro x _
      apply Finset.sum_congr rfl
      intro d _
      simp only [F, E, W, squareOutput_frame, squareOutput_phase, mul_assoc]
    _ = ∑ x : Matrix a (V ⊕ N) A,
        graphKernel χ ε x (firstCols ε k * g.1) * (∑ d, W x d) := by
      simp only [Finset.mul_sum]
    _ = ∑ j : GL a A,
        graphKernel χ ε (outputFrameEquiv ε k j).1 (firstCols ε k * g.1) *
          (∑ d, W (outputFrameEquiv ε k j).1 d) :=
      graphKernel_sum_fixed_orbit χ ε k g (fun x => ∑ d, W x d)
    _ = _ := by
      rw [Fintype.sum_prod_type]
      simp only [Finset.mul_sum, W, E, mul_assoc]

theorem normalized_kernel_weighted_const
    (χ : MulChar A ℂ) (ε : b ⊕ a ≃ V ⊕ N)
    (x : Matrix a (V ⊕ N) A) (y : Matrix (V ⊕ N) b A)
    (phase : ℂ) (coef : GL b A → ℂ)
    (h : ∀ g : GL b A, coef 1 = χ g.1.det * coef g) :
    ∀ f g : GL b A,
      ((Fintype.card (GL b A) : ℂ) * graphKernel χ ε x (y*f.1) * phase) * coef f =
      ((Fintype.card (GL b A) : ℂ) * graphKernel χ ε x (y*g.1) * phase) * coef g := by
  intro f g
  rw [graphKernel_mul_right, graphKernel_mul_right]
  calc
    _ = (Fintype.card (GL b A) : ℂ) * graphKernel χ ε x y * phase *
        (χ f.1.det * coef f) := by ring
    _ = (Fintype.card (GL b A) : ℂ) * graphKernel χ ε x y * phase * coef 1 := by
      rw [← h f]
    _ = (Fintype.card (GL b A) : ℂ) * graphKernel χ ε x y * phase *
        (χ g.1.det * coef g) := by rw [← h g]
    _ = _ := by ring

end Asterion

#print axioms Asterion.square_kernel_sum_reindexed
#print axioms Asterion.normalized_kernel_weighted_const
