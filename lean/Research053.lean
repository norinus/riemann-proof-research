import Mathlib
namespace Research053
theorem laguerre_factor (c : ℝ) :
    (2+c)^2+2*c+1=(1+c)*(5+c) := by ring
theorem laguerre_nonnegative (c : ℝ) (hc : -1 ≤ c) :
    0 ≤ (2+c)^2+2*c+1 := by
  rw [laguerre_factor]
  exact mul_nonneg (by linarith) (by linarith)
end Research053
#print axioms Research053.laguerre_nonnegative
