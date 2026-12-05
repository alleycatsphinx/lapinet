import New.Exchange.SquareLawFourier

/-! Source-level normalization and support of the complementary-frame kernel. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Asterion
variable {R a b n : Type} [CommRing R] [Fintype R]
    [Fintype a] [Fintype b] [Fintype n]
    (χ : MulChar R ℂ) (e : b ⊕ a ≃ n)

theorem graphKernel_support_iff (x : Matrix a n R) (y : Matrix n b R) :
    graphKernel χ e x y ≠ 0 ↔
      ∃ k : GL n R, (invLastRows e k, firstCols e k) = (x,y) := by
  constructor
  · exact exists_eq_of_graphKernel_ne_zero χ e x y
  · rintro ⟨k, h⟩
    have hx : invLastRows e k = x := congrArg Prod.fst h
    have hy : firstCols e k = y := congrArg Prod.snd h
    rw [← hx, ← hy, graphKernel_invLastRows_firstCols]
    apply div_ne_zero
    · exact fun h0 => (χ.apply_eq_zero_iff.mp h0) k.det.isUnit
    · exact_mod_cast (Fintype.card_ne_zero : Fintype.card (GL b R) ≠ 0)

theorem graphKernel_normalized_completion (k : GL n R) :
    (Fintype.card (GL b R) : ℂ) *
      graphKernel χ e (invLastRows e k) (firstCols e k) = χ k.1.det := by
  rw [graphKernel_invLastRows_firstCols]
  have hn : (Fintype.card (GL b R) : ℂ) ≠ 0 := by
    exact_mod_cast (Fintype.card_ne_zero : Fintype.card (GL b R) ≠ 0)
  field_simp

theorem graphKernel_normalized_finOrder (x : Matrix a n R) (y : Matrix n b R)
    (h : graphKernel χ e x y ≠ 0) :
    IsOfFinOrder ((Fintype.card (GL b R) : ℂ) * graphKernel χ e x y) := by
  obtain ⟨k, hk⟩ := (graphKernel_support_iff χ e x y).mp h
  have hx : invLastRows e k = x := congrArg Prod.fst hk
  have hy : firstCols e k = y := congrArg Prod.snd hk
  rw [← hx, ← hy, graphKernel_normalized_completion]
  exact χ.1.isOfFinOrder k.det.isUnit.isOfFinOrder

end Asterion

#print axioms Asterion.graphKernel_support_iff
#print axioms Asterion.graphKernel_normalized_completion
#print axioms Asterion.graphKernel_normalized_finOrder
