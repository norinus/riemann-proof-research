import Mathlib
set_option warningAsError true

namespace Research040

-- Scalar consequence of the full-gradient dual inequality.
-- This does NOT formalize the infinite weighted Hilbert space or Abel tail.
theorem full_certificate_gap (E lo hi J Ju d : ℝ)
    (hlo : lo ≤ E) (hhi : E ≤ hi)
    (hdual : E - J ≤ d) (hupper : d ≤ E)
    (hJ : J ≤ Ju) :
    lo - Ju ≤ d ∧ d ≤ hi ∧ hi - d ≤ hi - lo + Ju := by
  constructor
  · linarith only [hlo, hdual, hJ]
  constructor
  · linarith only [hupper, hhi]
  · linarith only [hlo, hdual, hJ]

-- The explicit six-period counterexample groups three weighted terms.
theorem block_positive (a b c : ℝ)
    (hab : b < a) (hc : 0 < c) :
    0 < (a - b + c) / 4 := by
  linarith only [hab, hc]

end Research040

#print axioms Research040.full_certificate_gap
#print axioms Research040.block_positive
