import Mathlib

namespace Research034

-- Algebraic fragment only; not the analytic obstruction.
theorem boundary_factor (a b C : ℝ)
    (h : (1-C)*b = -C*a) :
    (1-C)*(a+b) = (1-2*C)*a := by
  calc
    (1-C)*(a+b) = (1-C)*a + (1-C)*b := by ring
    _ = (1-C)*a + (-C*a) := by rw [h]
    _ = (1-2*C)*a := by ring

end Research034

#print axioms Research034.boundary_factor
