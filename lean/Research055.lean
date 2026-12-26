import Mathlib

namespace Research055

-- Scalar Schur-complement identity. Draft only, not kernel checked.
theorem schur_identity (a b c x y : ℝ) (ha : a ≠ 0) :
    a*x^2 + 2*b*x*y + c*y^2 =
      a*(x+b/a*y)^2 + (c-b^2/a)*y^2 := by
  field_simp [ha] <;> ring

theorem laguerre_margin (v : ℝ) (hv : 0 ≤ v) :
    (21/800 : ℝ) ≤ 2*v^2 + (29/8)*v + 21/800 := by
  nlinarith [sq_nonneg v]

end Research055
#print axioms Research055.schur_identity
#print axioms Research055.laguerre_margin
