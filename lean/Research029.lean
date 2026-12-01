import Mathlib

/-! Research 029: scalar square-completion identity only.
DRAFT: Lean/lake unavailable in execution environment.
The divisor transform and infinite weighted limit are not formalized. -/
namespace Research029

theorem complete_square (t S u v : ℝ)
    (ht : t * (1 + 3*S) = 1) :
    (t-u/2)^2 + 3*t^2*S + t*u + v = t + u^2/4 + v := by
  calc
    (t-u/2)^2 + 3*t^2*S + t*u + v =
        t*(t*(1+3*S)) + u^2/4 + v := by ring
    _ = t + u^2/4 + v := by rw [ht, mul_one]

#print axioms complete_square

end Research029
