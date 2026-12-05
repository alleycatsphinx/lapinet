import New.Exchange.GridMove

/-!
Explicit short-sum budgets, separate from the scalar square-cost counter.
This adapter preserves the original definitions at budgets of the form
tupleBound ^ n. It does not assert the strengthened square move.
-/
noncomputable section
open BigOperators Finset Fintype Function Matrix

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

def IsShortSumBudget (C : ℕ) (w : Finset (Node × Node))
    (Λ : GridDatum ϑ) : Prop :=
  ∃ X : Type, ∃ W : Finset X, ∃ (c : X → ℂ) (s : X → EdgeTuple ϑ),
    W.card ≤ C ∧
    (∀ x, c x ≠ 0 → IsOfFinOrder (c x) ∧ LeftInvOnMuEdges (s x) w) ∧
    ∀ f, Λ f = ∑ x ∈ W, c x * f (s x)

theorem shortSumBudget_iff_order (n : ℕ) (w : Finset (Node × Node))
    (Λ : GridDatum ϑ) :
    IsShortSumBudget (tupleBound ϑ ^ n) w Λ ↔ IsShortSum n w Λ := by
  rfl

theorem IsShortSumBudget.mono {C C' : ℕ} {w : Finset (Node × Node)}
    {Λ : GridDatum ϑ} (h : IsShortSumBudget C w Λ) (hle : C ≤ C') :
    IsShortSumBudget C' w Λ := by
  obtain ⟨X, W, c, s, hC, hc, hΛ⟩ := h
  exact ⟨X, W, c, s, hC.trans hle, hc, hΛ⟩

theorem IsShortSumBudget.of_fintype {C : ℕ} {w : Finset (Node × Node)}
    {Λ : GridDatum ϑ} {I : Type} [Fintype I]
    (c : I → ℂ) (s : I → EdgeTuple ϑ)
    (hC : Fintype.card I ≤ C)
    (hc : ∀ i, c i ≠ 0 → IsOfFinOrder (c i) ∧ LeftInvOnMuEdges (s i) w)
    (hΛ : ∀ f, Λ f = ∑ i, c i * f (s i)) :
    IsShortSumBudget C w Λ :=
  ⟨I, Finset.univ, c, s, by simpa using hC, hc, hΛ⟩

-- Remove zero terms and reindex a source certificate by Fin N.
theorem IsShortSumBudget.exists_fin_nonzero {C : ℕ} {w : Finset (Node × Node)}
    {Λ : GridDatum ϑ} (H : IsShortSumBudget C w Λ) :
    ∃ N : ℕ, N ≤ C ∧ ∃ (c : Fin N → ℂ) (s : Fin N → EdgeTuple ϑ),
      (∀ i, c i ≠ 0 ∧ IsOfFinOrder (c i) ∧ LeftInvOnMuEdges (s i) w) ∧
      ∀ f, Λ f = ∑ i, c i * f (s i) := by
  classical
  obtain ⟨X, W, c, s, hC, hc, hΛ⟩ := H
  let V := W.filter (fun i => c i ≠ 0)
  let e : Fin V.card ≃ V := V.equivFin.symm
  have hsub : V ⊆ W := Finset.filter_subset _ _
  refine ⟨V.card, (Finset.card_le_card hsub).trans hC,
    (fun i => c (e i)), (fun i => s (e i)), ?_, ?_⟩
  · intro i
    have hn : c (e i) ≠ 0 := (Finset.mem_filter.mp (e i).property).2
    exact ⟨hn, hc _ hn⟩
  · intro f
    rw [hΛ f]
    calc
      (∑ i ∈ W, c i * f (s i)) = ∑ i ∈ V, c i * f (s i) := by
        symm
        apply Finset.sum_subset hsub
        intro i hi hnot
        have hz : c i = 0 := by
          by_contra hn
          exact hnot (Finset.mem_filter.mpr ⟨hi, hn⟩)
        simp [hz]
      _ = _ := by
        rw [← Finset.sum_coe_sort V]
        exact (e.sum_comp (fun i : V => c i * f (s i))).symm

theorem IsShortSumBudget.bind {C K : ℕ} {w w' X} [Fintype X]
    {κ : EdgeTuple ϑ → X → ℂ} {t : EdgeTuple ϑ → X → EdgeTuple ϑ}
    {Λ : GridDatum ϑ} (N : Fintype.card X ≤ K)
    (H : ∀ S x, κ S x ≠ 0 → LeftInvOnMuEdges S w →
      IsOfFinOrder (κ S x) ∧ LeftInvOnMuEdges (t S x) w') :
    IsShortSumBudget C w Λ → IsShortSumBudget (C*K) w' (Λ.bind κ t)
  | ⟨_, W, c, s, h⟩ => ⟨_, W ×ˢ ⊤, (c • κ ∘ s).uncurry, (t ∘ s).uncurry,
      by simp [mul_le_mul', sum_product, mul_sum, *]; grind [IsOfFinOrder.mul]⟩

structure IsBudgetTidy (C : ℕ) (w : Finset (Node × Node))
    (Λ : GridDatum ϑ) where
  equivariant g : IsAdmissibleFamily g →
    ∀ f, Λ (f <| tupleAction g ·) = edgeCharProd g w * Λ f
  isShortSum : IsShortSumBudget C w Λ

theorem budgetTidy_iff_order (n : ℕ) (w : Finset (Node × Node))
    (Λ : GridDatum ϑ) :
    IsBudgetTidy (tupleBound ϑ ^ n) w Λ ↔ IsTidy n w Λ := by
  constructor
  · intro h
    exact ⟨h.equivariant, (shortSumBudget_iff_order n w Λ).mp h.isShortSum⟩
  · intro h
    exact ⟨h.equivariant, (shortSumBudget_iff_order n w Λ).mpr h.isShortSum⟩

end Data

#print axioms Data.shortSumBudget_iff_order
#print axioms Data.IsShortSumBudget.mono
#print axioms Data.budgetTidy_iff_order
#print axioms Data.IsShortSumBudget.of_fintype
#print axioms Data.IsShortSumBudget.bind
#print axioms Data.IsShortSumBudget.exists_fin_nonzero
