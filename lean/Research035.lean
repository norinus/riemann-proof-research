import Mathlib

namespace Research035

-- Algebraic fragments only. No analytic or RH verification claimed.
theorem vandermonde_three (x y z : ℝ) :
    y * z^2 - z * y^2 - x * (z^2-y^2) + x^2 * (z-y) =
      (y-x)*(z-x)*(z-y) := by
  ring

theorem vandermonde_positive (x y z : ℝ) (hxy : x < y) (hyz : y < z) :
    0 < (y-x)*(z-x)*(z-y) := by
  exact mul_pos (mul_pos (sub_pos.mpr hxy) (sub_pos.mpr (lt_trans hxy hyz)))
    (sub_pos.mpr hyz)

end Research035

#print axioms Research035.vandermonde_three
#print axioms Research035.vandermonde_positive
