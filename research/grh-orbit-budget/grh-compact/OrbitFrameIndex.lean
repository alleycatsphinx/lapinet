import New.Exchange.SquareLawFourier

/-! Explicit orbit indexing for completed frames. The chosen representatives
are arbitrary; all subsequent cost minimization occurs within these fibers. -/
noncomputable section
open Matrix MatMul Finset BigOperators Equiv Fintype Function MulChar IsPartner

namespace Asterion
variable {R a b n : Type} [CommRing R] [Fintype R]
    [Fintype a] [Fintype b] [Fintype n] (e : b ⊕ a ≃ n)

abbrev CompletedFrame := {y : Matrix n b R // ∃ k : GL n R, firstCols e k = y}

noncomputable instance : Fintype (CompletedFrame (R := R) e) :=
  Fintype.ofFinite _

def frameRight (y : CompletedFrame (R := R) e) (g : GL b R) :
    CompletedFrame (R := R) e := ⟨y.1 * g.1, by
  obtain ⟨k, hk⟩ := y.2
  obtain ⟨j, _, hy, _, _⟩ := exists_firstCols_eq_mul e k
    (⊤ : Subring R) g (by simp [mem_intGL]) (1 : GL a R) (by simp [mem_intGL]) (by simp [mem_intGL])
  exact ⟨j, hy.trans (congrArg (fun v => v * g.1) hk)⟩⟩

theorem frameRight_one (y : CompletedFrame (R := R) e) :
    frameRight e y 1 = y := by
  apply Subtype.ext
  change y.1 * (1 : Matrix b b R) = y.1
  simp

theorem frameRight_mul (y : CompletedFrame (R := R) e) (g h : GL b R) :
    frameRight e (frameRight e y g) h = frameRight e y (g*h) := by
  apply Subtype.ext
  change (y.1 * g.1) * h.1 = y.1 * (g.1*h.1)
  exact Matrix.mul_assoc _ _ _

theorem frameRight_injective (y : CompletedFrame (R := R) e) :
    Function.Injective (frameRight e y) := by
  intro g h he
  apply Units.val_injective
  obtain ⟨k, hk⟩ := y.2
  have hh : firstCols e k * g.1 = firstCols e k * h.1 := by
    rw [hk]
    exact congrArg Subtype.val he
  exact (mul_right_injective_of_inv _ _ (invFirstRows_mul_firstCols e k)) hh

def frameSetoid : Setoid (CompletedFrame (R := R) e) where
  r y z := ∃ g : GL b R, frameRight e y g = z
  iseqv := ⟨fun y => ⟨1, frameRight_one e y⟩,
    by
      rintro y z ⟨g, rfl⟩
      exact ⟨g⁻¹, by rw [frameRight_mul, mul_inv_cancel, frameRight_one]⟩,
    by
      rintro y z w ⟨g, rfl⟩ ⟨h, rfl⟩
      exact ⟨g*h, (frameRight_mul e y g h).symm⟩⟩

abbrev FrameOrbit := Quotient (frameSetoid (R := R) e)

noncomputable instance : Fintype (FrameOrbit (R := R) e) :=
  Fintype.ofFinite _

noncomputable def frameOrbitParam (p : FrameOrbit (R := R) e × GL b R) :
    CompletedFrame (R := R) e :=
  frameRight e p.1.out p.2

theorem frameOrbitParam_class (p : FrameOrbit (R := R) e × GL b R) :
    Quotient.mk (frameSetoid (R := R) e) (frameOrbitParam e p) = p.1 := by
  have h : Quotient.mk (frameSetoid (R := R) e) p.1.out =
      Quotient.mk (frameSetoid (R := R) e) (frameOrbitParam e p) :=
    Quotient.sound ⟨p.2, rfl⟩
  exact h.symm.trans (Quotient.out_eq p.1)

theorem frameOrbitParam_bijective :
    Function.Bijective (frameOrbitParam (R := R) e) := by
  constructor
  · rintro ⟨o,g⟩ ⟨o',g'⟩ h
    have ho : o = o' := by
      simpa only [frameOrbitParam_class] using
        congrArg (Quotient.mk (frameSetoid (R := R) e)) h
    subst o'
    have hg : g = g' := frameRight_injective e o.out h
    subst g'
    rfl
  · intro y
    let o : FrameOrbit (R := R) e := Quotient.mk _ y
    have h : Quotient.mk (frameSetoid (R := R) e) o.out =
        Quotient.mk (frameSetoid (R := R) e) y := Quotient.out_eq o
    obtain ⟨g,hg⟩ := Quotient.exact h
    exact ⟨(o,g), hg⟩

noncomputable def frameOrbitEquiv :
    FrameOrbit (R := R) e × GL b R ≃ CompletedFrame (R := R) e :=
  Equiv.ofBijective _ (frameOrbitParam_bijective e)

theorem frameOrbitEquiv_value (o : FrameOrbit (R := R) e) (g : GL b R) :
    (frameOrbitEquiv e (o,g)).1 = o.out.1 * g.1 := rfl

end Asterion

#print axioms Asterion.frameRight_injective
#print axioms Asterion.frameOrbitParam_class
#print axioms Asterion.frameOrbitParam_bijective
#print axioms Asterion.frameOrbitEquiv_value
