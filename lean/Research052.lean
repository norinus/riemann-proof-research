import Mathlib

set_option warningAsError true

namespace Research052

theorem eta_denominator_rational : (7 : ℚ)^4 < 2 * 6^4 := by
  norm_num

theorem prefix_square (x : ℝ) :
    x^2 / 2 - 1 ≤ (x - 1)^2 := by
  nlinarith [sq_nonneg (x - 2)]

theorem variation_budget (A e T U l b : ℝ)
    (hA : A ≤ 3*(b+1)/l^2)
    (hl : 0 < l)
    (h : 1 ≤ (3*l+6)*A + 1/l^3 + 2*b/l + 6*T*U) :
    1 - (3*l+6)*(3*(b+1)/l^2) - 1/l^3 - 2*b/l ≤ 6*T*U := by
  have hm := mul_le_mul_of_nonneg_left hA (show 0 ≤ 3*l+6 by linarith)
  linarith

end Research052

#print axioms Research052.eta_denominator_rational
#print axioms Research052.prefix_square
#print axioms Research052.variation_budget
