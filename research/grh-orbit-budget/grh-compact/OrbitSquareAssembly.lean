import OrbitNormalizedWitness
import OrbitSourceBudget

/-! The generic normalized exchange theorem applied to the exact GRH
certificate interface. The remaining source-specific obligation is to
instantiate the orbit data and identify the normalized sum with G(1). -/
noncomputable section
open BigOperators Finset Fintype Function Matrix

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

theorem exists_shortSumBudget_of_normalized_exchange
    {O F J : Type} [Fintype O] [Fintype F] [Nonempty F] [Fintype J]
    (C : ℕ) (w : Finset (Node × Node)) (Φ : GridDatum ϑ)
    (cost : O → F → ℕ) (c : ∀ o f, Fin (cost o f) → ℂ)
    (k : O → F → J → ℂ) (t : O → J → EdgeTuple ϑ)
    (hcost : (∑ o, ∑ f, cost o f) ≤ C)
    (hc : ∀ o f i, c o f i ≠ 0 → IsOfFinOrder (c o f i))
    (hk : ∀ o f j, k o f j ≠ 0 → IsOfFinOrder (k o f j))
    (ha : ∀ o f j i, k o f j * c o f i ≠ 0 → LeftInvOnMuEdges (t o j) w)
    (h : ∀ o f g j,
      k o f j * (∑ i, c o f i) = k o g j * (∑ i, c o g i))
    (hΦ : ∀ test : EdgeTuple ϑ → ℂ, Φ test =
      (∑ o, ∑ f, ∑ j, k o f j * (∑ i, c o f i) * test (t o j)) /
        (Fintype.card F : ℂ)) :
    ∃ C' : ℕ, Fintype.card F * C' ≤ Fintype.card J * C ∧
      IsShortSumBudget C' w Φ := by
  classical
  obtain ⟨pick, hb, hr, he⟩ :=
    Asterion.exists_normalized_witness_exchange cost c k t
      (fun S => LeftInvOnMuEdges S w) hc hk ha h
  let I := Σ o : O, J × Fin (cost o (pick o))
  let coeff (i : I) := k i.1 (pick i.1) i.2.1 * c i.1 (pick i.1) i.2.2
  let point (i : I) := t i.1 i.2.1
  refine ⟨Fintype.card I, hb.trans (Nat.mul_le_mul_left _ hcost), ?_⟩
  apply IsShortSumBudget.of_fintype coeff point le_rfl
  · intro i hn
    exact hr i.1 i.2.1 i.2.2 hn
  · intro test
    rw [hΦ test, he test]
    simp [I, coeff, point, Fintype.sum_sigma, Fintype.sum_prod_type]

end Data

#print axioms Data.exists_shortSumBudget_of_normalized_exchange
