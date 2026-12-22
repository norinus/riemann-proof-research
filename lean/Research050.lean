import Mathlib

set_option warningAsError true

namespace Research050

/-- Scalar polynomial factorization used in the sieve norm lower bound. -/
theorem square_difference (x : ℝ) :
    4 * (x - 1)^2 - x^2 = (x - 2) * (3*x - 2) := by
  ring

/-- The square lower bound for a block with a*j ≥ 2. -/
theorem square_of_large (x : ℝ) (hx : 2 ≤ x) :
    x^2 / 4 ≤ (x - 1)^2 := by
  have h1 : 0 ≤ x - 2 := by linarith
  have h2 : 0 ≤ 3*x - 2 := by linarith
  have h3 := mul_nonneg h1 h2
  rw [← square_difference] at h3
  linarith

end Research050

#print axioms Research050.square_difference
#print axioms Research050.square_of_large
