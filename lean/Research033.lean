import Mathlib

namespace Research033

-- Draft: the integer power reduction only, not the interpolation theorem.
theorem finite_threshold_pow (y q m : ℕ)
    (h : (2*y)^(8*m) ≤ q) : ((2*y)^(2*m))^4 ≤ q := by
  have he : (2*m)*4 = 8*m := by omega
  rw [← pow_mul, he]
  exact h

end Research033

#print axioms Research033.finite_threshold_pow
