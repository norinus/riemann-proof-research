import Mathlib

/- Algebraic component only. Draft: not compiled in the research run. -/
namespace Research031

theorem three_term_square (x y z : ℝ) :
    (x + y + z)^2 ≤ 3 * (x^2 + y^2 + z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]

theorem centered_quadratic (s h v u t : ℝ) (hs : s ≠ 0) :
    s * (u + h*t/s)^2 + (v - h^2/s)*t^2 =
      s*u^2 + 2*h*u*t + v*t^2 := by
  field_simp [hs] <;> ring

#print axioms three_term_square
#print axioms centered_quadratic

end Research031
