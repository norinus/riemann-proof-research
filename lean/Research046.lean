import Mathlib

set_option warningAsError true

namespace Research046

-- Scalar part only; the infinite dyadic argument is not formalized.
theorem dyadic_square (H L : ℝ) :
    2 - 4*H*L + H^2 = 2 - 4*L^2 + (H - 2*L)^2 := by
  ring

theorem dyadic_lower (H L : ℝ) :
    2 - 4*L^2 ≤ 2 - 4*H*L + H^2 := by
  rw [dyadic_square]
  linarith only [sq_nonneg (H - 2*L)]

theorem rational_barrier :
    (39/500 : ℚ) < 2 - 4*(189094979/272806380 : ℚ)^2 := by
  norm_num

end Research046

#print axioms Research046.dyadic_square
#print axioms Research046.dyadic_lower
#print axioms Research046.rational_barrier
