import Mathlib

set_option warningAsError true

namespace Research041

-- Scalar sublemma only; not a formal proof of the infinite-series theorem.
theorem pair_square_identity (p a b : ℝ) :
    2 * p * ((p + 1) * a^2 + (p - 1) * b^2)
      - (p^2 - 1) * (a - b)^2 =
      ((p + 1) * a + (p - 1) * b)^2 := by
  ring

theorem uniform_gap_bound (E d T a : ℝ)
    (ha : 0 ≤ a) (ht : T ≤ 4*a)
    (hg : E-d ≤ a*T) : E-d ≤ 4*a^2 := by
  calc
    E-d ≤ a*T := hg
    _ ≤ a*(4*a) := mul_le_mul_of_nonneg_left ht ha
    _ = 4*a^2 := by ring

end Research041

#print axioms Research041.pair_square_identity
#print axioms Research041.uniform_gap_bound
