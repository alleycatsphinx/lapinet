import OrbitFibers
import OrbitSquareAssembly

/-! Assemble a source certificate directly from a finite input witness and
a projection into the orbit/representative index. No uniform multiplicity
of the incoming witness is assumed. -/
noncomputable section
open BigOperators Finset Fintype Function Matrix

namespace Data
variable {P} {D : Data P} {ϑ : D.MFoldTwist}

theorem exists_shortSumBudget_of_orbit_fibers
    {I O F J : Type} [Fintype I] [Fintype O] [Fintype F]
    [Nonempty F] [Fintype J]
    (C : ℕ) (w : Finset (Node × Node)) (Φ : GridDatum ϑ)
    (p : I → O × F) (c : I → ℂ)
    (k : O → F → J → ℂ) (t : O → J → EdgeTuple ϑ)
    (hcost : Fintype.card I ≤ C)
    (hc : ∀ i, c i ≠ 0 → IsOfFinOrder (c i))
    (hk : ∀ o f j, k o f j ≠ 0 → IsOfFinOrder (k o f j))
    (ha : ∀ i j, k (p i).1 (p i).2 j * c i ≠ 0 →
      LeftInvOnMuEdges (t (p i).1 j) w)
    (h : ∀ o f g j,
      k o f j * (∑ i ∈ Asterion.fiberTerms p (o,f), c i) =
      k o g j * (∑ i ∈ Asterion.fiberTerms p (o,g), c i))
    (hΦ : ∀ test : EdgeTuple ϑ → ℂ, Φ test =
      (∑ i, ∑ j, k (p i).1 (p i).2 j * c i * test (t (p i).1 j)) /
        (Fintype.card F : ℂ)) :
    ∃ C' : ℕ, Fintype.card F * C' ≤ Fintype.card J * C ∧
      IsShortSumBudget C' w Φ := by
  classical
  let W (o : O) (f : F) := Asterion.fiberTerms p (o,f)
  let cost (o : O) (f : F) := (W o f).card
  let e (o : O) (f : F) : Fin (cost o f) ≃ W o f := (W o f).equivFin.symm
  let a (o : O) (f : F) (i : Fin (cost o f)) := c (e o f i)
  have hproj (o : O) (f : F) (i : Fin (cost o f)) :
      p (e o f i) = (o,f) := by
    exact (Finset.mem_filter.mp (e o f i).property).2
  have hsum (o : O) (f : F) :
      (∑ i, a o f i) = ∑ i ∈ W o f, c i := by
    rw [← Finset.sum_coe_sort (W o f)]
    exact (e o f).sum_comp (fun i : W o f => c i)
  apply exists_shortSumBudget_of_normalized_exchange C w Φ cost a k t
  · change (∑ o, ∑ f, (Asterion.fiberTerms p (o,f)).card) ≤ C
    have hcard := Asterion.sum_fiberTerms_card p
    rw [Fintype.sum_prod_type] at hcard
    exact hcard.le.trans hcost
  · intro o f i
    exact hc _
  · exact hk
  · intro o f j i hn
    have hh := ha (e o f i) j
    rw [hproj] at hh
    exact hh hn
  · intro o f g j
    rw [hsum, hsum]
    exact h o f g j
  · intro test
    rw [hΦ test]
    congr 1
    simp_rw [hsum]
    let T : O × F → ℂ := fun z => ∑ j, k z.1 z.2 j * test (t z.1 j)
    have H := Asterion.sum_fiberTerms_weight p c T
    rw [Fintype.sum_prod_type] at H
    calc
      (∑ i, ∑ j, k (p i).1 (p i).2 j * c i * test (t (p i).1 j)) =
          ∑ i, c i * T (p i) := by
        apply Finset.sum_congr rfl
        intro i _
        simp only [T, Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro j _
        ring
      _ = ∑ o, ∑ f, (∑ i ∈ W o f, c i) * T (o,f) := H.symm
      _ = _ := by
        apply Finset.sum_congr rfl
        intro o _
        apply Finset.sum_congr rfl
        intro f _
        change (∑ i ∈ W o f, c i) * (∑ j, k o f j * test (t o j)) =
          ∑ j, k o f j * (∑ i ∈ W o f, c i) * test (t o j)
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro j _
        ring

end Data

#print axioms Data.exists_shortSumBudget_of_orbit_fibers
