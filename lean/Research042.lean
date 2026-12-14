import Mathlib

set_option warningAsError true

namespace Research042

-- Scalar square completion only. The CRT, divisor, and limit steps remain unformalized.
theorem mean_square_identity (D m t : ℝ) :
    (1 + 3 * D) * ((m - D * t / 2)^2 + D * t^2 / 12) - m^2 =
      D / 12 * ((1 + 3 * D) * t - 6 * m)^2 := by
  ring

theorem mean_square_nonnegative (D m t : ℝ) (hD : 0 ≤ D) :
    0 ≤ (1 + 3 * D) * ((m - D * t / 2)^2 + D * t^2 / 12) - m^2 := by
  rw [mean_square_identity]
  exact mul_nonneg (div_nonneg hD (by norm_num)) (sq_nonneg _)

end Research042

#print axioms Research042.mean_square_identity
#print axioms Research042.mean_square_nonnegative
