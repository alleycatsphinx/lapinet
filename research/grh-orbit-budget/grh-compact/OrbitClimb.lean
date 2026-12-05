import OrbitCrudeRoute
import OrbitRouteBounds

/-! Source-specific route composition and conversion to a linear witness order. -/
noncomputable section
open BigOperators Finset Fintype Function Matrix

variable {P : Parameters} (D : Data P)

def Data.HasBudgetClimb {j : ℕ} (h : j ≤ D.m) :=
  ∃ d : D.MFoldTwist → ℂˣ, D.CostsSquares (2*j*j) (d ·) ∧
    ∀ (n : D.MFoldTwist → ℕ) Λ,
      (∀ ϑ, IsBudgetTidy (n ϑ) (D.path 0) (Λ ϑ)) →
      ∃ n' : D.MFoldTwist → ℕ, ∃ Φ,
        (∀ ϑ, (∏ i ∈ Finset.range j, Asterion.stageSource (D.routeGauge ϑ) i) * n' ϑ ≤
          (∏ i ∈ Finset.range j, Asterion.stageTarget (D.routeGauge ϑ) i) *
          (∏ i ∈ Finset.range j, D.diagonalShear ϑ i) * n ϑ) ∧
        (∀ ϑ, IsBudgetTidy (n' ϑ) (D.path j) (Φ ϑ)) ∧
        ∀ T : _ → ℂ,
          (∀ g, ∃ β, ∀ x, gridPeriod Φ x h g = β * T x) →
          ∀ g, ∃ β, ∀ x, gridPeriod Λ x zero_le g = β * (T x / d x.1)

theorem Data.gridPeriod_climb_budget {j : ℕ} (h : j ≤ D.m) : D.HasBudgetClimb h := by
  induction' j with j ih
  · use 1, .one
    intro n Λ H
    refine ⟨n, Λ, by simp, H, ?_⟩
    simp
  obtain ⟨c, g, X⟩ := ih (by omega)
  obtain ⟨d, g', Y⟩ := D.hasBudgetRouteStep (show j < D.m from h)
  refine ⟨d*c, g'.mul g (by nlinarith), ?_⟩
  intro n Λ hΛ
  obtain ⟨n₁, Φ, b₁, q₁, X'⟩ := X n Λ hΛ
  obtain ⟨n₂, Ψ, b₂, q₂, Y'⟩ := Y n₁ Φ q₁
  refine ⟨n₂, Ψ, ?_, q₂, ?_⟩
  · intro ϑ
    have H := Data.row_budget_compose _ _ _ _ _ _ _ (b₁ ϑ) (b₂ ϑ)
    simp only [Finset.prod_range_succ]
    simpa only [mul_assoc, mul_left_comm, mul_comm] using H
  · intro T hT
    simpa [div_div] using X' _ (Y' T hT)

def Data.HasLinearRoute :=
  ∃ d : D.MFoldTwist → ℂˣ, D.CostsSquares (2*D.m*D.m) (d ·) ∧
    ∀ Λ, (∀ ϑ, IsTidy (4*D.m) (D.path 0) (Λ ϑ)) →
      ∃ Φ, (∀ ϑ, IsTidy (7*D.m-1) (D.path D.m) (Φ ϑ)) ∧
        ∀ T : _ → ℂ, (∀ g, ∃ β, ∀ x, gridPeriod Φ x le_rfl g = β * T x) →
          ∀ g, ∃ β, ∀ x, gridPeriod Λ x zero_le g = β * (T x / d x.1)

theorem Data.gridPeriod_climb_linear (hm : 0 < D.m) : D.HasLinearRoute := by
  obtain ⟨d, hd, H⟩ := D.gridPeriod_climb_budget (j := D.m) le_rfl
  refine ⟨d, hd, ?_⟩
  intro Λ hΛ
  obtain ⟨n', Φ, hb, hΦ, hperiod⟩ := H (fun ϑ => tupleBound ϑ ^ (4*D.m)) Λ
    (fun ϑ => (budgetTidy_iff_order (4*D.m) (D.path 0) (Λ ϑ)).mpr (hΛ ϑ))
  refine ⟨Φ, ?_, hperiod⟩
  intro ϑ
  let f := D.routeGauge ϑ
  let k := D.m-1
  have hk : k+1 = D.m := by dsimp [k]; omega
  have hf (z : Bool) (i j : ℕ) : 0 < f z i j := Fintype.card_pos
  have hS : 0 < ∏ j ∈ Finset.range (k+1), Asterion.stageSource f j := by
    apply Finset.prod_pos
    intro j _
    exact Nat.mul_pos (Nat.mul_pos (Finset.prod_pos fun i _ => hf false i j)
      (Finset.prod_pos fun i _ => hf true i j)) (hf false j j)
  have hB := Asterion.budget_of_balance _ _ _ _ _ _ _ hS
    (Asterion.two_grid_balance f k hf)
    (show (∏ i ∈ Finset.range (k+1), Asterion.stageSource f i) * n' ϑ ≤
      (∏ i ∈ Finset.range (k+1), Asterion.stageTarget f i) *
      (∏ i ∈ Finset.range (k+1), D.diagonalShear ϑ i) * tupleBound ϑ ^ (4*D.m) by
        simpa only [hk, f] using hb ϑ)
  have hV : 0 < Asterion.initialVolume f k :=
    Nat.mul_pos (Nat.mul_pos (Finset.prod_pos fun j _ => hf false 0 (j+1))
      (Finset.prod_pos fun j _ => hf true 0 (j+1))) (hf false 0 0)
  have hF : Asterion.finalVolume f k ≤ tupleBound ϑ ^ (2*D.m-1) :=
    Data.final_boundary_volume_le ϑ k hk
  have hQ : (∏ j ∈ Finset.range (k+1), D.diagonalShear ϑ j) ≤ tupleBound ϑ ^ D.m := by
    rw [hk]
    exact Data.diagonal_shear_product_le ϑ
  have hN : n' ϑ ≤ tupleBound ϑ ^ (7*D.m-1) := by
    calc
      n' ϑ = 1 * n' ϑ := by simp
      _ ≤ Asterion.initialVolume f k * n' ϑ := Nat.mul_le_mul_right _ hV
      _ ≤ _ := hB
      _ ≤ (tupleBound ϑ ^ (2*D.m-1) * tupleBound ϑ ^ D.m) * tupleBound ϑ ^ (4*D.m) :=
        Nat.mul_le_mul (Nat.mul_le_mul hF hQ) (Nat.le_refl _)
      _ = tupleBound ϑ ^ (7*D.m-1) := by rw [← pow_add, ← pow_add]; congr 1; omega
  exact (budgetTidy_iff_order (7*D.m-1) (D.path D.m) (Φ ϑ)).mp
    ⟨(hΦ ϑ).1, (hΦ ϑ).2.mono hN⟩

#print axioms Data.gridPeriod_climb_budget
#print axioms Data.gridPeriod_climb_linear
