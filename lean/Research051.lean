import Mathlib

set_option warningAsError true

namespace Research051

theorem prefix_square (x : ℝ) :
    x^2 / 2 - 1 ≤ (x - 1)^2 := by
  nlinarith [sq_nonneg (x - 2)]

theorem pair_square (x y : ℝ) :
    (x-y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x+y)]

theorem weighted_two_term (a b u v : ℝ) :
    (a*u+b*v)^2 ≤ (a^2+b^2)*(u^2+v^2) := by
  nlinarith [sq_nonneg (a*v-b*u)]

end Research051

#print axioms Research051.prefix_square
#print axioms Research051.pair_square
#print axioms Research051.weighted_two_term
