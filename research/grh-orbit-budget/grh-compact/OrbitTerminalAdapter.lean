import OrbitRouteBounds

/-! Linear witness order is strictly smaller for the source's admissible m.
The adapter permits reuse of the original terminal estimates without
changing their scalar-cost or arithmetic hypotheses. -/
namespace Data

theorem orbit_m_pos {P} (D : Data P) : 0 < D.m := by
  rw [D.m_eq_two_mul_varrho_add_two]
  omega

theorem linear_order_lt_original {P} (D : Data P) :
    7 * D.m - 1 < 4 * D.m + 2 * D.m * D.m := by
  have hm : 2 ≤ D.m := by
    rw [D.m_eq_two_mul_varrho_add_two]
    omega
  have hmul : 2 * D.m ≤ D.m * D.m := Nat.mul_le_mul_right D.m hm
  rw [Nat.mul_assoc 2 D.m D.m]
  omega

theorem IsTidy.orbit_mono {P} {D : Data P} {ϑ : D.MFoldTwist}
    {w : Finset (Node × Node)} {Λ : GridDatum ϑ} {n k : ℕ}
    (h : IsTidy n w Λ) (hn : n ≤ k) : IsTidy k w Λ := by
  have h' := (budgetTidy_iff_order n w Λ).mpr h
  have hb : 0 < tupleBound ϑ := Nat.pow_pos Fintype.card_pos
  exact (budgetTidy_iff_order k w Λ).mp
    ⟨h'.1, h'.2.mono (Nat.pow_le_pow_right hb hn)⟩

theorem IsTidy.linear_to_original {P} {D : Data P} {ϑ : D.MFoldTwist}
    {Λ : GridDatum ϑ} (h : IsTidy (7*D.m-1) (D.path D.m) Λ) :
    IsTidy (4*D.m+2*D.m*D.m) (D.path D.m) Λ :=
  h.orbit_mono D.linear_order_lt_original.le

end Data

#print axioms Data.orbit_m_pos
#print axioms Data.linear_order_lt_original
#print axioms Data.IsTidy.orbit_mono
#print axioms Data.IsTidy.linear_to_original
