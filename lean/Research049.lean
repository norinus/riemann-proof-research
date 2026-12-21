import Mathlib
set_option warningAsError true
namespace Research049

/-- Scalar induction step for the finite-prime filter, not the infinite inversion. -/
theorem harmonic_sieve_step (C d p : ℝ) (hd : d ≠ 0) (hp : p ≠ 0) :
    C / d - C / (d * p) = (C / d) * (1 - 1 / p) := by
  field_simp [hd, hp] <;> ring

/-- A summation-by-parts step with a jump at a multiple. -/
theorem abel_step (S T g h : ℝ) :
    g * (S - T) = (g - h) * S + h * S - g * T := by
  ring

end Research049
#print axioms Research049.harmonic_sieve_step
#print axioms Research049.abel_step
