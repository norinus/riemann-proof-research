import Mathlib
set_option warningAsError true
namespace Research048
/-- Scalar core of the signed certificate. Not the infinite-sum theorem. -/
theorem signed_descent (E B D U t b : ℝ)
    (hD : D ≤ U) (hB : t*b ≤ t*B)
    (hstep : t*U = b) :
    E - 2*t*B + t^2*D ≤ E - t*b := by
  have h1 : t^2*D ≤ t^2*U :=
    mul_le_mul_of_nonneg_left hD (sq_nonneg t)
  have h2 : t^2*U = t*b := by
    calc
      t^2*U = t*(t*U) := by ring
      _ = t*b := by rw [hstep]
  nlinarith only [h1, h2, hB]
theorem descent_identity (E B D t : ℝ) :
    (E - 2*t*B + t^2*D)*D - (E*D-B^2) = (D*t-B)^2 := by
  ring
end Research048
#print axioms Research048.signed_descent
#print axioms Research048.descent_identity
