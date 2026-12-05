import OrbitRowLadder
import OrbitTwoGrid
import New.Exchange.RowsReached
import New.Exchange.GridFirstColumns

/-! Preserve the source seesaw identities and scalar costs while propagating exact budgets. -/
noncomputable section
open BigOperators Fintype Function Matrix MeasureTheory Real Space Submodule

variable {P : Parameters} (D : Data P)

abbrev Data.routeGauge (ϑ : D.MFoldTwist) (z : Bool) (i j : ℕ) :=
  gaugeCard ϑ z i j

abbrev Data.diagonalShear (ϑ : D.MFoldTwist) (j : ℕ) :=
  Fintype.card (Matrix Unit (D.GridIndex false (j+1) j) (gridModulus ϑ).ResRing)

def Data.HasBudgetRouteStep {j : ℕ} (h : j < D.m) :=
  ∃ d : D.MFoldTwist → ℂˣ, D.CostsSquares (4*j+2) (d ·) ∧
    ∀ (n : D.MFoldTwist → ℕ) Λ,
      (∀ ϑ, IsBudgetTidy (n ϑ) (D.path j) (Λ ϑ)) →
      ∃ n' : D.MFoldTwist → ℕ, ∃ Φ,
        (∀ ϑ, Asterion.stageSource (D.routeGauge ϑ) j * n' ϑ ≤
          Asterion.stageTarget (D.routeGauge ϑ) j * D.diagonalShear ϑ j * n ϑ) ∧
        (∀ ϑ, IsBudgetTidy (n' ϑ) (D.path (j+1)) (Φ ϑ)) ∧
        ∀ T : _ → ℂ,
          (∀ g, ∃ β, ∀ x, gridPeriod Φ x h g = β * T x) →
          ∀ g, ∃ β, ∀ x, gridPeriod Λ x h.le g = β * (T x / d x.1)

set_option maxHeartbeats 4000000 in
lemma Data.hasBudgetRouteStep {j} (h : j < D.m) : D.HasBudgetRouteStep h := by
  obtain ⟨⟨t, o⟩, ⟨ι, ν, s⟩, H, κ₀, σ, c₃, g₃, Q⟩ := D.t_odd, gridSpace_subdiag j,
    exists_modKernel_flip_line (gridSpace ..) (-(-1) ^ j), exists_squareLaw_grid false h h
  rw [neg_neg, ← mul_neg_one (_ ^ j), ← pow_succ] at H
  generalize flipPoly (E := D.E) _ _ = τ at H
  choose κ₁ c₁ g₁ H₁ using (descent_past_gridPathMap_budget h · .refl); let N := D.GridIndex false j.succ j
  choose ψ c hc H using fun ϑ ↦
    H (gridModulus ϑ) (gridChar ϑ false j N) (gridChar ϑ true j N) (Modulus.flipScalar _ ^ j)
  use c₁ false * c₁ true * c₃ * c⁻¹,
    (((g₁ _).mul (g₁ _) .refl).mul g₃ .refl).mul (.of_norm_sq_eq_mul_card_zpow _ 1
    (card N) (by simpa [field, eq_comm] using hc)) (by omega), fun n Λ hΛ ↦ ?_
  choose n₁ Φ₁ hb₁ q₁ e₁ using (H₁ _ · _ _ _ (by simp [gridPath, legEdges]) (hΛ _))
  choose n₂ Φ₂ hb₂ q₂ e₂ using (H₁ _ · _ _ _ (by simp [gridPath, legEdges]) (q₁ _))
  simp [↓Finset.insert_union] at q₂
  let u := D.gridDiagEquiv
  choose n₀ Φ₀ hb₀ q₀ e₀ using (q₂ · |>.exists_square_move_budget (_, _, _) ι.symm (u _) (u _) (ψ _) (Q _) (R :=
    (_, _, _)) (by simp [IsAdmissibleFamily, update, h.ne']; clear * -; bound)
    (by simp [gridPath, legEdges]; clear * - h; grind))
  refine ⟨n₀, Φ₀, ?_, by simpa +arith [path, gridPath, Finset.range_add_one] using q₀, ?_⟩
  · intro ϑ
    have h12 := row_budget_compose _ _ _ _ _ _ _ (hb₁ ϑ) (hb₂ ϑ)
    have h123 := row_budget_compose _ _ _ _ _ _ _ h12 (hb₀ ϑ)
    simpa [Asterion.stageSource, Asterion.stageTarget, routeGauge, diagonalShear,
      gaugeCard, Fintype.card_prod, mul_assoc, mul_left_comm, mul_comm] using h123
  intro T X g
  choose _ _ _ _ _ _ E using @IsBudgetTidy.isShortSum _ D; let e := (G.reindex (E := D.E) _ ν).symm
  have : Continuous e := G.continuous_reindex _ (by simp [← ν, comp_def])
  have t x := by simpa [e, ← s] using (gridSpace ..).height_reindex _ ν (e x)
  refine (seesaw_periods _ (c := fun x ↦ T x / (c₃ / c) x.1) (T := gridSpace ..) (E <|
    q₂ ·.1) (isEdgeFamily_grid (·.1) true rfl) (isEdgeFamily_grid _ false rfl) fun P _ ↦ mul_le.2 ?_
    (mem_rename_range_mul (.map id (.map ι.symm (u _ ∘ .inl))) (.map id (.map ι.symm (u _ ∘ .inr)))
    (by simp [reindex_equiv (u _)]) P)).imp' (κ₁ false * κ₁ true * ·) fun β b x ↦
    ((e₁ _ _ (fun S ↦ diagonalPeriodForm _ _ g _) ?_).trans congr(_ * $((e₂ _ _ (fun S ↦
    (diagonalPeriodForm _ h.le g).flip _) ?_).trans congr(_ * $(b x))))).trans (by simp [field])
  rintro _ ⟨A, rfl⟩ _ ⟨B, rfl⟩
  let K 𝔪 a z Ψ : ModerateWeight (gridSpace ..) (gridSpace ..) := ⟨⟨fun x ↦
    z * modKernel (gridSpace ..) (signedSpace _ fun _ ↦ (-1) ^ j.succ) a WeilData.upsilonU1 𝔪 Ψ
    (τ B) (e x) (1, 𝔪.flipScalar ^ j * 𝔪.flipScalar), by fun_prop [modKernel]⟩, ⟨e, ‹_›⟩, ⟨_, _, (by
    simp; grw [modKernel, pairTheta, ((pairThetaKer ..).isModerate ..).choose_spec.choose_spec, t ·,
      mul_assoc])⟩, 1, by simp [t, e]⟩
  have Z 𝔪 a z ψ x r G (F y : GridForm ..) : periodPairing G (K 𝔪 a z (matrixFourier ψ (Pi.single
    x 1))) r F y = z * ∑ k, ψ (k * x).trace * periodPairing G (K 𝔪 a 1 (Pi.single k 1)) r F y := by
    simp [periodPairing, ← integral_const_mul, ← integral_finsetSum,
      (integrable_moderate_mul_forms G ..).const_mul]
    simp [K, modKernel, pairTheta, modDatum_eq_sum _ _ (matrixFourier _ _), matrixFourier,
      Finset.sum_mul, Finset.mul_sum]; ac_rfl
  refine' subset_span ⟨A, _, _, fun r ↦ (seesaw_periods _ (E <| q₀ ·.1) (isEdgeFamily_grid _ true
    rfl) (isEdgeFamily_grid _ false rfl) fun _ _ ↦ subset_span ⟨_, _, _, X, fun _ _ _ _ ↦ _⟩).imp'
    (κ₀ * ·) fun β b o ↦ (congrArg _ (funext fun S ↦ Z ..)).trans ((map_smul _ (c o.1).1 _).trans
    (congr(_ * $((e₀ _ (fun S k ↦ (gridPathMap S _ j _ (levelIndex .. • o.2.1),
    periodPairing _ (K _ (gridChar o.1 true j N) 1 (Pi.single k 1)) r (gridPathMap S _ j
    _ o.2.2))) _).trans congr(_ * $(b o)))).trans (by simp [field]))), fun _ _ _ _ ↦ _⟩
  on_goal 4 => simp [K]; erw [← H, eq_comm, mul_comm, ← modKernel_sum_left,
    ← modKernel_reindex (u _) (D.gridDiagEquiv_spec h.le) _ ν, ← gridSpace_diag h.le, ← s]; congr 1
  on_goal 2 => simp [K]; erw [mul_comm, ← modKernel_sum_right, ← modKernel_reindex _ ν
    (u _) (D.gridDiagEquiv_spec h), ← gridSpace_diag h, ← s]; congr! -closePost 1
  any_goals exact (by simp +contextual [gridPathMap_congr · ·])
  all_goals clear * - o e u; simp [gridChar, card_gridIndex, mul_assoc, ← pow_succ, *, e,
    funext_iff, ← ext_iff, reindex_equiv ι.symm, reindex_equiv (u _), Prod.map_comp_map] <;> grind

#print axioms Data.hasBudgetRouteStep
