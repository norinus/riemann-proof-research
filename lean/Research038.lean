import Mathlib

namespace Research038

-- Algebraic fragment only. Not a formal proof of Gram coercivity or RH.
theorem gap_contraction (E E' d eta : ℝ)
    (h : E' ≤ E - eta * (E - d)) :
    E' - d ≤ (1 - eta) * (E - d) := by
  linarith only [h]

theorem half_weak_gap (E E' d q eta : ℝ)
    (hstep : E' ≤ E - q / 2)
    (hscore : 2 * eta * (E - d) ≤ q) :
    E' - d ≤ (1 - eta) * (E - d) := by
  linarith only [hstep, hscore]

end Research038

#print axioms Research038.gap_contraction
#print axioms Research038.half_weak_gap
