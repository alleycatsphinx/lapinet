import OrbitClimb
import OrbitTerminalAdapter
import New.Exchange.CrudeRows

/-! Downstream insertion of the verified linear route. The coarse original result
is preserved; the explicit terminal estimate exposes the witness factor before
the original exponential rounding. -/

open Fintype Function Matrix MeasureTheory Real Space Submodule

variable {P : Parameters} (D : Data P)

-- Match the transparency boundary in the original CrudeRows proof.
seal HCParam.dsKernel

lemma Data.endPeriod_le_explicit {n : ℕ} {Λ : GridDatum 1} {y} (h :
  IsTidy n (D.path D.m) Λ) (hy : FixedByEndLevels 1 y)
  (σ : ℂ ≃+* ℂ) {B : _ → ℝ} (k : ∀ z g, weylNormSq (σ ∘ (D.endToAlgForm z (y z)).1 g) ≤ B z) :
  ‖σ (endPeriod Λ y)‖ ≤ (tupleBound (1 : D.MFoldTwist) ^ n : ℝ) *
    ((D.b₁ * D.r ^ 4 : ℕ) ^ (D.b₁ * D.r ^ 4) : ℝ) ^ 3 *
    exp (D.x ^ 99 * D.b ^ 2) ^ (4 * D.m + 1) * √(B false) * √(B true) := by
  choose a b _ using boxes_endWeightData_le
  let G := (D.x ^ 99 * D.b ^ 2).exp
  have hn z j h : _ ≤ G := (D.card_stdClasses_le_exp_mul_log (K := endLevel 1 z j) (1 * _) (a z h)
    (by with_unfolding_all exact
    Modulus.principalLevel_le_levelOfSubgroup norm_mul_gProd_pow_mem_modulus)).trans
    (by simpa [G] using D.le_of_hasLogBound)
  choose _ q r using endPeriod_mem h hy (fun z j _ v ↦ √(weylNormSq (σ ∘ v)) ≤ G ^ j * √(B z))
    σ.toRingHom (M := 1) (fun x z j o g h v u ↦ have k := ((D.endWeightData z).2.2.1 j).1
    ((P.norm_jet_le_of_isAdmissibleComb
      (P.isAdmissibleComb_vacuumDatum 1 (by simp [apply_ite, ite_le_one])) ..).2 1 k v).trans (by
    rcases D.hasLogUpper_of_le (a z o), D.hasLogUpper_of_le (a z o.le)
    simp_rw [Finset.sum_range, ← sum_prod_type']
    grw [pow_succ' G, mul_assoc G, le_abs_self (log (_ / _)), le_exp_log (_ * 1), ← exp_add,
      (Finset.single_le_sum (by simp) (by simp)).trans
      (k.1.sum_diagramWeight_eq_boxes.trans_le (b z o))]
    gcongr; simpa [G, card_𝔪, prod_q_chosenPlace, twist_one_spec] using D.le_of_hasLogBound))
    (by simp [sqrt_le_sqrt, k]) fun u v ↦ ((D.endBranching.2.1.choose_spec.2.2 _
    (b _ le_rfl) ..).trans (by grw [u, v])).trans_eq' (by simp [entrywise])
  let ⟨v, u, s⟩ := Set.mem_nsmul_iff_sum.1 r
  grw [← s, map_sum, norm_sum_le_of_le _ (by simpa [-univ_bool] using u), Fin.sum_const]
  simp [-Nat.card_eq_fintype_card, ← mul_assoc, mul_right_comm _ √(B false)]
  grw [hn, hn, q]
  · simp [G, ← pow_add, ← pow_mul, mul_assoc, mul_left_comm, mul_comm]
    ring_nf
    exact le_rfl
  all_goals grind

set_option maxHeartbeats 4000000 in
lemma Data.crude_rows_linear : ∃ c : _ → ℂˣ, D.CostsSquares (2 * D.m * D.m) (c ·) ∧ span ℂ {y |
    (∀ ϑ l [Fact l.Prime] ι, l.Coprime ϑ.levelNorm →
  (c ϑ / c 1 : ℂ) • D.iotaAtLevel ϑ y ∈ LevelPlaces.LevelForm.integralForms (l := l) ι) ∧
  ∀ (σ : ℂ ≃+* ℂ) g, weylNormSq (σ ∘ (D.ι .one y).1 g) ≤ exp (D.x₁ ^ 2 * D.b ^ 2)} = ⊤ := by
  choose Λ q g α r R J using D.exists_isTidy_integral_eq_gridPeriod; choose N n C B using
    D.exists_mul_endPeriod_mem_embValRing
  choose c hc H using D.gridPeriod_climb_linear (by have := D.m_eq_two_mul_varrho_add_two; omega)
  choose Φ hΦ H using H Λ q
  choose A L l m o using
    exists_dual_pairing_of_isHCParam D.isHCParam_Y ((D.endWeightData _).2.2.2 0 bot_le)
  choose β H using H _ (D.gridPeriod_eq_endPeriod Φ) g; use c, hc, eq_top_mono ?_ R
  simp_rw [H] at J; set β := α * β
  choose t f using show Associated β (β / β) by by_cases β = 0 <;> simp [*]
  choose a b _ using boxes_endWeightData_le
  let e := (D.gridSpace 0 ..).algFormEquiv ((D.endWeightData true).2.2.2 0 bot_le)
    (principalLevel _ D.gridLevelGen)
  let ξ ϑ x v : levelSpace (algFormRep (D.endWeightData false).1 (endDetExp false 0))
    (levelY ϑ D.m) := deltaForm _ _ 1 x v
  let Ξ ϑ x v := (D.endToAlgForm false).symm (ξ ϑ x v).1
  have h' ϑ x v : D.endToAlgForm _ (Ξ ϑ x v) = _ := (endToAlgForm ..).4 _
  erw [r.range_eq_map, ← e.range, e.range_eq_map, ← span_isShort_eq_top (B :=
    (D.x ^ 99 * D.b ^ 2).exp) (classAut_eq_bot_of_le_chosenLevel (principalLevel_le_chosenLevel
    piGBar_dvd_gridLevelGen) (a _ zero_le)) P.cycloConductor_mem_different (by grw [b, a] <;> simp)
    (by grw [shortBasisConst, a _ zero_le]; exact le_exp_of_log_le D.le_of_hasLogBound), map_span,
    e.image_eq_preimage_symm, map_span_le]
  have E ϑ x v (φ : D.gridLevelForms _) : FixedByEndLevels ϑ (·.rec (Ξ ϑ x v) φ.1) := Bool.rec
    (h' .. ▸ levelSpace_anti (Subgroup.map_mono fun k b ↦ funext fun i ↦ by simpa using! (congrArg
    (·.1.map (modulusResidue _ (places_levelModulus.ge ⟨i, rfl⟩))) b)) (ξ ..).2)
    (levelSpace_anti (endLevel_le_principalLevel ..) (e.symm φ).2)
  have δ (η : ℤ) ϑ x v φ : v ⬝ᵥ A.map (↑) *ᵥ (((c ϑ).1 / c 1) • D.ι ϑ ((t.1 * c 1 * η * N / card
    (WeylIndex (D.Y D.m) D.columnsY)) • r φ)).1 x =
    η * (β / β * (N * endPeriod (Φ ϑ) (·.rec (Ξ ϑ x v) φ.1))) := by
    obtain ⟨p, q⟩ := J ϑ (Ξ ϑ x v) φ, ((D.iotaAtLevel ϑ (r φ)).algFormRep_eq_self_of_mem (k := ·))
    erw [← ofAlgForm_toAlgForm D.isHCParam_Y (liftChainY _ _ _),
      integral_mul_eq_classIntegral D.isHCParam_Y (D.levelY ϑ _) (isAutomorphic_algFormCoeff _) _
      (l _ _), classIntegral_eq_classSum, classSum_deltaForm fun _ ↦ .mk' (· ⬝ᵥ _) (by simp)] at p
    simpa [← f, n, field, -card_pi, mul_comm (c ϑ).1, mul_assoc] using! congr(η * N * $p)
    intros; rw [levelSpace_smoothFormRep_apply (χ := 1) (by simpa)]; simpa using! L ..
    intro _ h g; simpa using! congr($((ξ ..).2 ⟨_, h⟩).1 g ⬝ᵥ _ *ᵥ $(q _ h).1 g)
  refine fun φ k ↦ (smul_mem_iff _ ?_).1 (subset_span ⟨fun ϑ p _ _ q ↦
    weylGauge_le_one_of_integralAbove _ fun x _ i ↦ congr($(mul_left_cancel₀ (by simp)
    (congr($(m.choose_spec _) i).symm.trans (δ ..))) ∈ embValRing).mpr (mul_mem
    (by simp [div_self_le_one]) (B (hΦ ϑ) (E ϑ x _ φ) q (Bool.rec (fun y ↦ h'
    .. ▸ (weylGauge_deltaForm_le (by simp)).trans <| by simp [IsUltrametricDist.norm_intCast_le_one,
    weylGauge_le_one_iff, *]) (by simpa using! k.1 p ·)))), fun σ x ↦ (o _).elim fun w ⟨u, v⟩ ↦
    u ▸ ?_⟩)
  simp [n, -card_pi]
  have s := D.endPeriod_le ((hΦ 1).orbit_mono (D.linear_order_lt_original.le)) (E 1 x (σ.symm ∘ w) φ) σ (B := (ite · (D.x ^ 99 * D.b ^ 2).exp
    (weylNormSq w))) (Bool.rec (fun _ ↦ h' .. ▸ (weylNormSq_deltaForm_le (by simp) ..).trans
    (by simp [D.classAut_eq_bot_of_le_chosenLevel (levelY_le_chosenLevel ..) (a false zero_le),
    comp_def])) (k.2 σ))
  have e := congr(‖$((PolyRep.coe_weylNormSq w).trans ((v w).symm.trans (.trans
    (by simp [dotProduct, mulVec]; rfl) congr(σ $(δ _ 1 _ (σ.symm ∘ w) _)))))‖).le
  simp [abs_of_nonneg, ← mul_assoc, le_of_lt] at e s
  nth_grw 1 [hookNumber_le (by exact b false zero_le), div_self_le_one, s, C, ← mul_assoc,
    ← mul_assoc, mul_right_comm] at e
  exact (sqrt_le_iff.1 (div_sqrt ▸ div_le_of_le_mul₀ (by simp) (by positivity) e)).2.trans
    (le_exp_of_log_le (by simpa [log_mul, ← exp_half, NeZero.ne] using D.le_of_hasLogBound))

#print axioms Data.endPeriod_le_explicit
#print axioms Data.crude_rows_linear
