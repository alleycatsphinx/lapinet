import New.Exchange.SquareLawFourier

/-! Exact outgoing frame multiplicity, using the original completion maps. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Asterion
variable {R a b n : Type} [CommRing R] [Fintype R]
    [Fintype a] [Fintype b] [Fintype n]
    (e : b ⊕ a ≃ n)

abbrev lastColsFrame (k : GL n R) : Matrix n a R :=
  k.1.submatrix id (e ∘ Sum.inr)

theorem lastRows_lastCols (k : GL n R) :
    invLastRows e k * lastColsFrame e k = 1 := by
  simp [lastColsFrame, invLastRows, ← submatrix_mul]
  exact Matrix.submatrix_one _ (e.injective.comp Sum.inr_injective)

theorem completion_decomposition (k : GL n R) :
    firstCols e k * invFirstRows e k +
      lastColsFrame e k * invLastRows e k = 1 := by
  rw [← fromCols_mul_fromRows]
  have h₁ : fromCols (firstCols e k) (lastColsFrame e k) =
      k.1.submatrix id e := by
    ext i j
    cases j <;> rfl
  have h₂ : fromRows (invFirstRows e k) (invLastRows e k) =
      k⁻¹.1.submatrix e id := by
    ext i j
    cases i <;> rfl
  rw [h₁, h₂, submatrix_mul_equiv]
  simp

theorem quotient_factor_source (k l : GL n R)
    (hy : firstCols e l = firstCols e k) :
    invLastRows e l =
      (invLastRows e l * lastColsFrame e k) * invLastRows e k := by
  have hzero : invLastRows e l * firstCols e k = 0 := by
    rw [← hy]
    exact invLastRows_mul_firstCols e l
  calc
    invLastRows e l = invLastRows e l * (1 : Matrix n n R) := by simp
    _ = invLastRows e l * (firstCols e k * invFirstRows e k +
        lastColsFrame e k * invLastRows e k) := by rw [completion_decomposition]
    _ = (invLastRows e l * lastColsFrame e k) * invLastRows e k := by
      simp [Matrix.mul_add, ← Matrix.mul_assoc, hzero]

theorem compatible_frame_equiv (k : GL n R) :
    Nonempty (GL a R ≃
      {x : Matrix a n R // ∃ l : GL n R,
        firstCols e l = firstCols e k ∧ invLastRows e l = x}) := by
  classical
  let S := {x : Matrix a n R // ∃ l : GL n R,
        firstCols e l = firstCols e k ∧ invLastRows e l = x}
  let f : GL a R → S := fun g => ⟨g.1 * invLastRows e k, by
    obtain ⟨l, _, h₁, h₂, _⟩ :=
      exists_firstCols_eq_mul e k (⊤ : Subring R) (1 : GL b R)
        (by simp [mem_intGL]) g (by simp [mem_intGL]) (by simp [mem_intGL])
    exact ⟨l, by simpa using h₁, h₂⟩⟩
  refine ⟨Equiv.ofBijective f ⟨?_, ?_⟩⟩
  · intro g g' h
    apply Units.val_injective
    have he : g.1 * invLastRows e k = g'.1 * invLastRows e k :=
      congrArg Subtype.val h
    exact (mul_left_injective_of_inv _ _ (lastRows_lastCols e k)) he
  · rintro ⟨x, l, hy, hx⟩
    have h₁ := quotient_factor_source e k l hy
    have h₂ := quotient_factor_source e l k hy.symm
    let g : GL a R := ⟨invLastRows e l * lastColsFrame e k,
      invLastRows e k * lastColsFrame e l, by
        rw [← Matrix.mul_assoc, ← h₁, lastRows_lastCols], by
        rw [← Matrix.mul_assoc, ← h₂, lastRows_lastCols]⟩
    refine ⟨g, Subtype.ext ?_⟩
    change g.1 * invLastRows e k = x
    exact h₁.symm.trans hx

theorem compatible_frame_card (k : GL n R) :
    Nat.card {x : Matrix a n R // ∃ l : GL n R,
      firstCols e l = firstCols e k ∧ invLastRows e l = x} =
    Nat.card (GL a R) := by
  obtain ⟨f⟩ := compatible_frame_equiv e k
  exact Nat.card_congr f.symm

end Asterion

#print axioms Asterion.lastRows_lastCols
#print axioms Asterion.completion_decomposition
#print axioms Asterion.quotient_factor_source
#print axioms Asterion.compatible_frame_equiv
#print axioms Asterion.compatible_frame_card
