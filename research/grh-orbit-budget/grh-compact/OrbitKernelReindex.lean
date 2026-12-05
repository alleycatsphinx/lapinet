import OrbitSourceFrames
import OrbitSourceKernel
import OrbitFrameIndex

/-! The kernel sum can be indexed by the *same* GL_a labels at every
incoming frame in an orbit. The representative is independent of cost. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Asterion
variable {R a b n : Type} [CommRing R] [Fintype R]
    [Fintype a] [Fintype b] [Fintype n]
    (χ : MulChar R ℂ) (e : b ⊕ a ≃ n)

abbrev CompatibleFrame (k : GL n R) :=
  {x : Matrix a n R // ∃ l : GL n R,
    firstCols e l = firstCols e k ∧ invLastRows e l = x}

noncomputable def outputFrameEquiv (k : GL n R) :
    GL a R ≃ CompatibleFrame e k :=
  Classical.choice (compatible_frame_equiv e k)

theorem kernel_support_fixed_orbit (k : GL n R) (g : GL b R)
    (x : Matrix a n R) :
    graphKernel χ e x (firstCols e k * g.1) ≠ 0 ↔
      ∃ l : GL n R, firstCols e l = firstCols e k ∧ invLastRows e l = x := by
  rw [graphKernel_mul_right]
  have hn : χ g.1.det ≠ 0 :=
    fun h => (χ.apply_eq_zero_iff.mp h) g.det.isUnit
  rw [mul_ne_zero_iff, and_iff_right hn, graphKernel_support_iff]
  constructor
  · rintro ⟨l, hl⟩
    exact ⟨l, congrArg Prod.snd hl, congrArg Prod.fst hl⟩
  · rintro ⟨l, hy, hx⟩
    exact ⟨l, Prod.ext hx hy⟩

theorem graphKernel_sum_fixed_orbit (k : GL n R) (g : GL b R)
    (f : Matrix a n R → ℂ) :
    (∑ x, graphKernel χ e x (firstCols e k * g.1) * f x) =
      ∑ j : GL a R,
        graphKernel χ e (outputFrameEquiv e k j).1 (firstCols e k * g.1) *
        f (outputFrameEquiv e k j).1 := by
  classical
  let P (x : Matrix a n R) := ∃ l : GL n R,
    firstCols e l = firstCols e k ∧ invLastRows e l = x
  let F (x : Matrix a n R) := graphKernel χ e x (firstCols e k * g.1) * f x
  letI : Fintype (CompatibleFrame e k) := Fintype.ofFinite _
  change (∑ x, F x) = ∑ j : GL a R, F (outputFrameEquiv e k j).1
  calc
    (∑ x, F x) = ∑ x ∈ Finset.univ.filter P, F x := by
      symm
      apply Finset.sum_subset (Finset.filter_subset _ _)
      intro x _ hx
      have hn : ¬ P x := by simpa using hx
      have hz : graphKernel χ e x (firstCols e k * g.1) = 0 := by
        by_contra hn'
        exact hn ((kernel_support_fixed_orbit χ e k g x).mp hn')
      simp [F, hz]
    _ = ∑ x : CompatibleFrame e k, F x.1 := by
      symm
      simpa only [Finset.subtype_univ] using
        (Finset.sum_subtype_eq_sum_filter (s := (Finset.univ : Finset (Matrix a n R))) (p := P) F)
    _ = _ := ((outputFrameEquiv e k).sum_comp
      (fun x : CompatibleFrame e k => F x.1)).symm

end Asterion

#print axioms Asterion.kernel_support_fixed_orbit
#print axioms Asterion.graphKernel_sum_fixed_orbit
