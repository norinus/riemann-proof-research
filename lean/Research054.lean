import Mathlib

namespace Research054

def disc (A B C D : ℝ) : ℝ :=
  B^2*C^2 - 4*A*C^3 - 4*B^3*D - 27*A^2*D^2 + 18*A*B*C*D

theorem normalized_cubic (a b : ℝ) :
    disc (a^2*b) (3*a) 3 1 =
      27*a^2*(4*(1-a)*(1-b)-(1-a*b)^2) := by
  unfold disc
  ring

theorem strict_quadratic_witness :
    (17/5 : ℚ)^2 - (29/10)*(239/60) = 1/120 := by
  norm_num

theorem cubic_witness :
    disc (559/120) (3*(239/60)) (3*(17/5)) (29/10) =
      -(923/160000) := by
  norm_num [disc]

theorem laguerre_margin (v : ℝ) (hv : 0 ≤ v) :
    (18/25 : ℝ) ≤ 2*v^2 + (11/2)*v + 18/25 := by
  nlinarith [sq_nonneg v]

end Research054
#print axioms Research054.normalized_cubic
#print axioms Research054.cubic_witness
