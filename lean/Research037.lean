import Mathlib

namespace Research037

-- Algebraic certificate only; no infinite-sum or RH theorem.
theorem descent_certificate (E B D b U : ℝ)
    (hb : 0 ≤ b) (hB : b ≤ B) (hD : D ≤ U) (hU : 0 < U) :
    E - 2 * (b / U) * B + (b / U)^2 * D ≤ E - b^2 / U := by
  have ht : 0 ≤ b / U := div_nonneg hb (le_of_lt hU)
  have h1 : 2 * (b / U) * b ≤ 2 * (b / U) * B :=
    mul_le_mul_of_nonneg_left hB (by positivity)
  have h2 : (b / U)^2 * D ≤ (b / U)^2 * U :=
    mul_le_mul_of_nonneg_left hD (sq_nonneg _)
  have heq : 2 * (b / U) * b - (b / U)^2 * U = b^2 / U := by
    field_simp
    <;> ring
  linarith

end Research037

#print axioms Research037.descent_certificate
