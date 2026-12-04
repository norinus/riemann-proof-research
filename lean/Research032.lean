import Mathlib

namespace Research032

-- Draft algebraic ingredients only; Fourier and asymptotic statements not formalized.
theorem two_term_square (a b : ℝ) :
    (a + b)^2 ≤ 2 * (a^2 + b^2) := by
  nlinarith [sq_nonneg (a - b)]

theorem three_term_square (a b c : ℝ) :
    (a + b + c)^2 ≤ 3 * (a^2 + b^2 + c^2) := by
  nlinarith [sq_nonneg (a - b), sq_nonneg (a - c), sq_nonneg (b - c)]

end Research032

#print axioms Research032.two_term_square
#print axioms Research032.three_term_square
