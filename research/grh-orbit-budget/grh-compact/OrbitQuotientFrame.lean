import Mathlib

/-!
Complementary quotient frames factor uniquely through any chosen quotient
frame. All identities are over a commutative ring, not merely a field.
-/
namespace Asterion

theorem quotient_frame_factor {R N B A : Type*} [CommRing R]
    [Fintype N] [Fintype B] [Fintype A] [DecidableEq N]
    (y : Matrix N B R) (l : Matrix B N R)
    (z : Matrix N A R) (x₀ x : Matrix A N R)
    (hdec : y*l + z*x₀ = 1) (hxy : x*y = 0) :
    x = (x*z)*x₀ := by
  calc
    x = x * (1 : Matrix N N R) := by simp
    _ = x * (y*l + z*x₀) := by rw [hdec]
    _ = (x*y)*l + (x*z)*x₀ := by simp [Matrix.mul_add, Matrix.mul_assoc]
    _ = (x*z)*x₀ := by simp [hxy]

theorem quotient_frame_change_of_basis {R N B A : Type*} [CommRing R]
    [Fintype N] [Fintype B] [Fintype A] [DecidableEq N] [DecidableEq A]
    (y : Matrix N B R) (l l' : Matrix B N R)
    (z z' : Matrix N A R) (x₀ x : Matrix A N R)
    (hdec : y*l + z*x₀ = 1) (hdec' : y*l' + z'*x = 1)
    (hxy : x*y = 0) (h₀y : x₀*y = 0)
    (hz : x₀*z = 1) (hz' : x*z' = 1) :
    x = (x*z)*x₀ ∧ (x*z)*(x₀*z') = 1 ∧ (x₀*z')*(x*z) = 1 := by
  have hf := quotient_frame_factor y l z x₀ x hdec hxy
  have hf' := quotient_frame_factor y l' z' x x₀ hdec' h₀y
  refine ⟨hf, ?_, ?_⟩
  · calc
      (x*z)*(x₀*z') = ((x*z)*x₀)*z' := by simp [Matrix.mul_assoc]
      _ = x*z' := by rw [← hf]
      _ = 1 := hz'
  · calc
      (x₀*z')*(x*z) = ((x₀*z')*x)*z := by simp [Matrix.mul_assoc]
      _ = x₀*z := by rw [← hf']
      _ = 1 := hz

theorem quotient_frame_mul_injective {R N A : Type*} [CommRing R]
    [Fintype N] [Fintype A] [DecidableEq A]
    (x₀ : Matrix A N R) (z : Matrix N A R)
    (hz : x₀*z = 1) :
    Function.Injective (fun g : Matrix A A R => g*x₀) := by
  intro g g' h
  have h' := congrArg (fun u : Matrix A N R => u*z) h
  simpa [Matrix.mul_assoc, hz] using h'

end Asterion

#print axioms Asterion.quotient_frame_factor
#print axioms Asterion.quotient_frame_change_of_basis
#print axioms Asterion.quotient_frame_mul_injective
