import Mathlib

set_option warningAsError true

namespace Research039

-- Algebraic part of the finite-distance certificate, not the whole analytic argument.
theorem dual_square_bound (P x A Q L : ℝ)
    (hQ : x ^ 2 ≤ Q) (hL : L ≤ A * x) :
    P - A ^ 2 ≤ P - 2 * L + Q := by
  nlinarith [sq_nonneg (x - A)]

theorem certified_bracket (d P J lo hi T : ℝ)
    (hmin : P - J ≤ d) (htrial : d ≤ P + T)
    (hlo : lo ≤ P) (hhi : P ≤ hi) :
    lo - J ≤ d ∧ d ≤ hi + T := by
  constructor <;> linarith

end Research039

#print axioms Research039.dual_square_bound
#print axioms Research039.certified_bracket
