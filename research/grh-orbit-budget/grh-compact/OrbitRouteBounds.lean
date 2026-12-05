import OrbitRouteVolume

/-! Source-specific bounds for diagonal shear and final gauge boundary. -/
open BigOperators Finset Fintype Matrix

namespace Data

theorem diagonal_shear_card_le_tupleBound {P} {D : Data P}
    (ϑ : D.MFoldTwist) {j : ℕ} (hj : j < D.m) :
    Fintype.card (Matrix Unit (D.GridIndex false (j+1) j)
      (gridModulus ϑ).ResRing) ≤ tupleBound ϑ := by
  have h := card_gridIndex_le (D := D) (z := false)
    (i := j+1) (j := j) (by omega)
  erw [card_fun, card_fun, ← pow_mul, tupleBound]
  simp only [Fintype.card_unit, Nat.mul_one]
  apply Nat.pow_le_pow_right Fintype.card_pos
  exact h.trans (by rw [pow_two]; exact Nat.le_mul_self _)

theorem diagonal_shear_product_le {P} {D : Data P} (ϑ : D.MFoldTwist) :
    (∏ j ∈ Finset.range D.m,
      Fintype.card (Matrix Unit (D.GridIndex false (j+1) j)
        (gridModulus ϑ).ResRing)) ≤ tupleBound ϑ ^ D.m := by
  calc
    _ ≤ ∏ _j ∈ Finset.range D.m, tupleBound ϑ :=
      Finset.prod_le_prod' fun j hj => diagonal_shear_card_le_tupleBound ϑ (Finset.mem_range.mp hj)
    _ = _ := by simp

theorem final_boundary_volume_le {P} {D : Data P} (ϑ : D.MFoldTwist)
    (k : ℕ) (hk : k+1 = D.m) :
    (∏ i ∈ Finset.range k, Fintype.card
      (GL (D.GridIndex false (i+1) (k+1)) (gridModulus ϑ).ResRing)) *
    (∏ i ∈ Finset.range k, Fintype.card
      (GL (D.GridIndex true (i+1) (k+1)) (gridModulus ϑ).ResRing)) *
    Fintype.card (GL (D.GridIndex false (k+1) (k+1)) (gridModulus ϑ).ResRing)
    ≤ tupleBound ϑ ^ (2*D.m-1) := by
  have h (z : Bool) : (∏ i ∈ Finset.range k, Fintype.card
      (GL (D.GridIndex z (i+1) (k+1)) (gridModulus ϑ).ResRing)) ≤ tupleBound ϑ ^ k := by
    calc
      _ ≤ ∏ _i ∈ Finset.range k, tupleBound ϑ := Finset.prod_le_prod' (fun i hi =>
        gaugeCard_le_tupleBound ϑ (z,i+1,k+1) (by simp at hi ⊢; omega))
      _ = _ := by simp
  have hdiag := gaugeCard_le_tupleBound ϑ (false,k+1,k+1) (by simp; omega)
  calc
    _ ≤ (tupleBound ϑ ^ k * tupleBound ϑ ^ k) * tupleBound ϑ :=
      Nat.mul_le_mul (Nat.mul_le_mul (h false) (h true)) hdiag
    _ = tupleBound ϑ ^ (2*D.m-1) := by
      rw [← pow_add, ← pow_succ]
      congr 1
      omega

end Data

#print axioms Data.diagonal_shear_card_le_tupleBound
#print axioms Data.diagonal_shear_product_le
#print axioms Data.final_boundary_volume_le
