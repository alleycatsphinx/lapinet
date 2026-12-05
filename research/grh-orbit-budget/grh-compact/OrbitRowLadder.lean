import OrbitSquareMove
import New.Exchange.RowLadder

/-! Budgeted row descent, retaining the source period identity and scalar costs. -/
noncomputable section
open BigOperators Finset Fintype Function Matrix

namespace Data

abbrev gaugeCard {P} {D : Data P} (ϑ : D.MFoldTwist) (z : Bool) (i j : ℕ) :=
  Fintype.card (GL (D.GridIndex z i j) (gridModulus ϑ).ResRing)

theorem row_budget_compose (A B x y C E F : ℕ)
    (h₁ : A * E ≤ B * C) (h₂ : x * F ≤ y * E) :
    (A*x) * F ≤ (B*y) * C := by
  calc
    (A*x)*F = A*(x*F) := by ring
    _ ≤ A*(y*E) := Nat.mul_le_mul_left _ h₂
    _ = y*(A*E) := by ring
    _ ≤ y*(B*C) := Nat.mul_le_mul_left _ h₁
    _ = (B*y)*C := by ring

set_option maxHeartbeats 2000000 in
lemma descent_past_gridPathMap_budget {P} {D : Data P} {a b} (h : b < D.m) z (h' : a ≤ b) : ∃ κ, ∃ c :
    _ → ℂˣ, D.CostsSquares a (c ·) ∧ ∀ ϑ n w Λ,
  (∀ e ∈ w, z ∉ [e.1.1, e.2.1] ∨ ∃ i ≥ a, e = rowEdge z i b) →
  IsBudgetTidy n (w ∪ D.gridPath z a b) Λ →
  ∃ n' : ℕ, ∃ Φ,
    (∏ i ∈ Finset.range a, gaugeCard ϑ z i b) * n' ≤
      (∏ i ∈ Finset.range a, gaugeCard ϑ z (i+1) (b+1)) * n ∧
    IsBudgetTidy n' (insert (verticalEdge z a b) (D.gridPath z a (b + 1)) ∪ w) Φ ∧ ∀ F
  (l : EdgeTuple ϑ → _ →ₗ[ℂ] ℂ), DependsOn l w → Λ (fun S ↦ l S (gridPathMap S z a b F)) =
  κ / c ϑ * Φ fun S ↦ l S (descentMove (S (verticalEdge z a b)) (gridPathMap S z a _ F)) := by
  induction' a with a i
  · use 1, 1, .one, fun _ n w Λ _ C ↦ ⟨n, Λ, by simp, by
      convert! C using 1; simp [gridPath, legEdges]; grind, by simp [gridPathMap,
      legDescents.eq_1 _ z b, h]⟩
  choose κ' c' g' H' using i (by lia)
  choose κ σ c g Q using exists_squareLaw_grid z (h.trans' h') h
  use κ' * κ, c' * c, g'.mul g .refl, fun ϑ n w Λ _ C ↦ ?_
  simp [gridPath, Finset.range_add_one] at C ⊢
  obtain ⟨n₁, Φ, hbudget₁, C, M⟩ := H' ϑ _ _ Λ (by grind) (w.insert_union .. ▸ C)
  simp [↓Finset.insert_union, gridPath] at C
  obtain ⟨n₂, Φ', hbudget₂, C', M'⟩ := C.exists_square_move_budget (p := (z,a,b)) (Q := (z,a,b))
    (v := (z,a,b+1)) (U := (z,a+1,b)) (R := (z,a+1,b+1)) (z,a+1,b+1)
    (.refl _) (.sumEmpty ..) (.sumEmpty _ Empty) 1 (Q ϑ) (by
    simp [IsAdmissibleFamily, Units.ext_iff, ← Matrix.ext_iff]; grind)
    (by simp [-Prod.forall]; grind [legEdges])
  refine ⟨n₂, ?_, Φ', C', fun F l hl ↦ (M F (l · ∘ₗ _) (by grind [DependsOn])).trans ?_⟩
  · have h₂ : gaugeCard ϑ z a b * n₂ ≤ gaugeCard ϑ z (a+1) (b+1) * n₁ := by
      have hEmpty : Fintype.card (Matrix Empty (D.GridIndex z (a+1) b)
          (gridModulus ϑ).ResRing) = 1 := by
        rw [Fintype.card_congr Matrix.of.symm, Fintype.card_fun, Fintype.card_empty, pow_zero]
      simpa [gaugeCard, Fintype.card_prod, hEmpty] using hbudget₂
    have hcombined := row_budget_compose _ _ _ _ _ _ _ hbudget₁ h₂
    simpa [Finset.prod_range_succ, mul_assoc, mul_left_comm, mul_comm] using hcombined
  · simpa [Fintype.card_congr Matrix.of.symm, ← mul_assoc, div_mul_div_comm] using! congr(κ' / _ *
      $(M' (fun S _ ↦ (gridPathMap S z a _ F, l S)) (by clear * - hl; grind [DependsOn,
      gridPathMap_congr, gridPath])))

end Data

#print axioms Data.row_budget_compose
#print axioms Data.descent_past_gridPathMap_budget
