import Mathlib

namespace Research036

-- Algebraic fragment only; not the analytic obstruction theorem.
theorem cumulative_two_rows (a b c d : ℝ) :
    a * (b + d) - b * (a + c) = a * d - b * c := by ring

theorem low_residual_single (r w E : ℝ) (hw : 0 < w)
    (h : w * r^2 ≤ E) : r^2 ≤ E / w := by
  exact (le_div_iff₀ hw).2 (by nlinarith [h])

end Research036

#print axioms Research036.cumulative_two_rows
#print axioms Research036.low_residual_single
