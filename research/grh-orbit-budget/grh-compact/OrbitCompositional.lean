import OrbitRouteProduct

/-! Generic symmetry-aware compositional certificates.
The block-local lemma and refinement lemma are independent of GRH and E8.
They do not assert geometric separation or freeness without hypotheses. -/
open BigOperators Finset

namespace Asterion.Compositional

variable {ι β α : Type} [DecidableEq α]

/-- Combine the occupancy of a finite family at one block. -/
def merge (I : Finset ι) (s : ι → β → Finset α) (b : β) : Finset α :=
  I.biUnion fun i => s i b

/-- Empty blocks remain empty. If at most one component uses a block,
the local update agrees with independent updates. -/
theorem block_glue (F : β → Finset α → Finset α)
    (h0 : ∀ b, F b ∅ = ∅)
    (x y : β → Finset α)
    (hsep : ∀ b, x b = ∅ ∨ y b = ∅) :
    ∀ b, F b (x b ∪ y b) = F b (x b) ∪ F b (y b) := by
  intro b
  rcases hsep b with h | h <;> simp [h, h0]

/-- At most one selected component occupies each block. This is an exact
multi-component certificate, not an assumption about metric distance. -/
theorem family_glue [DecidableEq ι] (F : β → Finset α → Finset α)
    (h0 : ∀ b, F b ∅ = ∅)
    (I : Finset ι) (s : ι → β → Finset α)
    (hsep : ∀ i ∈ I, ∀ j ∈ I, i ≠ j → ∀ b, s i b = ∅ ∨ s j b = ∅) :
    ∀ b, F b (merge I s b) = merge I (fun i b => F b (s i b)) b := by
  induction I using Finset.induction_on with
  | empty => simp [merge, h0]
  | @insert i I hi ih =>
    intro b
    have hI : ∀ j ∈ I, ∀ k ∈ I, j ≠ k → ∀ b, s j b = ∅ ∨ s k b = ∅ :=
      fun j hj k hk hne => hsep j (Finset.mem_insert_of_mem hj) k (Finset.mem_insert_of_mem hk) hne
    have hsplit : s i b = ∅ ∨ merge I s b = ∅ := by
      by_cases he : s i b = ∅
      · exact Or.inl he
      · right
        apply Finset.eq_empty_iff_forall_notMem.mpr
        intro a ha
        obtain ⟨j, hj, haj⟩ := Finset.mem_biUnion.mp ha
        have hij : i ≠ j := fun h => hi (h ▸ hj)
        have hz := (hsep i (Finset.mem_insert_self i I) j (Finset.mem_insert_of_mem hj) hij b).resolve_left he
        simp [hz] at haj
    have hg := block_glue F h0 (s i) (merge I s) (fun b => by
      by_cases he : s i b = ∅
      · exact Or.inl he
      · right
        apply Finset.eq_empty_iff_forall_notMem.mpr
        intro a ha
        obtain ⟨j, hj, haj⟩ := Finset.mem_biUnion.mp ha
        have hij : i ≠ j := fun h => hi (h ▸ hj)
        have hz := (hsep i (Finset.mem_insert_self i I) j (Finset.mem_insert_of_mem hj) hij b).resolve_left he
        simp [hz] at haj) b
    have hr := ih hI b
    change F b (I.biUnion fun i => s i b) = (I.biUnion fun i => F b (s i b)) at hr
    simpa only [merge, Finset.biUnion_insert, hr] using hg

/-- Pairwise separation of envelopes certifies all independent choices. -/
theorem envelope_separation {κ : ι → Type}
    (E : ι → β → Finset α) (S : (i : ι) → κ i → β → Finset α)
    (hsub : ∀ i c b, S i c b ⊆ E i b)
    (hsep : ∀ i j, i ≠ j → ∀ b, E i b = ∅ ∨ E j b = ∅)
    (c : (i : ι) → κ i) :
    ∀ i j, i ≠ j → ∀ b, S i (c i) b = ∅ ∨ S j (c j) b = ∅ := by
  intro i j hij b
  rcases hsep i j hij b with h | h
  · left
    exact Finset.subset_empty.mp (h ▸ hsub i (c i) b)
  · right
    exact Finset.subset_empty.mp (h ▸ hsub j (c j) b)

/-- Time-dependent deterministic iteration. -/
def run {X : Type} (F : ℕ → X → X) (x : X) : ℕ → X
  | 0 => x
  | n+1 => F n (run F x n)

/-- Local commuting squares compose without enumerating global histories. -/
theorem refinement {X Y : Type} (F : ℕ → X → X) (G : ℕ → Y → Y)
    (E : ℕ → Y → X) (y : Y) (n : ℕ)
    (h : ∀ t < n, ∀ z, F t (E t z) = E (t+1) (G t z)) :
    run F (E 0 y) n = E n (run G y n) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [run]
    rw [ih (fun t ht => h t (by omega)), h n (by omega)]

/-- An exact encoding quotient can identify concrete boundary states
only when future decoding is compatible with the transition. -/
theorem quotient_refinement {X Y : Type} (F : ℕ → X → X) (G : ℕ → Y → Y)
    (D : ℕ → X → Y) (x : X) (n : ℕ)
    (h : ∀ t < n, ∀ z, D (t+1) (F t z) = G t (D t z)) :
    D n (run F x n) = run G (D 0 x) n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [run]
    rw [h n (by omega), ih (fun t ht => h t (by omega))]

/-- The arithmetic counterpart: interface multiplicities cancel when
the global balance identity holds. -/
theorem boundary_budget (S T Q C : ℕ → ℕ) (n Vi Vo : ℕ)
    (hS : 0 < ∏ i ∈ Finset.range n, S i)
    (hbalance : (∏ i ∈ Finset.range n, S i) * Vo =
      (∏ i ∈ Finset.range n, T i) * Vi)
    (hstep : ∀ i < n, S i * C (i+1) ≤ T i * Q i * C i) :
    Vi * C n ≤ Vo * (∏ i ∈ Finset.range n, Q i) * C 0 :=
  Asterion.budget_of_balance _ _ _ _ _ _ _ hS hbalance
    (Asterion.product_budget_chain S T Q C n hstep)

end Asterion.Compositional

#print axioms Asterion.Compositional.block_glue
#print axioms Asterion.Compositional.family_glue
#print axioms Asterion.Compositional.envelope_separation
#print axioms Asterion.Compositional.refinement
#print axioms Asterion.Compositional.quotient_refinement
#print axioms Asterion.Compositional.boundary_budget
