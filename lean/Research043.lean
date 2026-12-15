import Mathlib

set_option warningAsError true

namespace Research043

-- Algebraic ingredients only. Prime Gram/Euler product and infinite sums remain unformalized.
theorem weighted_pair_identity (p x y : ℝ) :
    2*p*((p+1)*x^2 + (p-1)*y^2) -
      (p^2-1)*(x-y)^2 = ((p+1)*x+(p-1)*y)^2 := by
  ring

theorem weighted_pair_nonnegative (p x y : ℝ) :
    (p^2-1)*(x-y)^2 ≤ 2*p*((p+1)*x^2 + (p-1)*y^2) := by
  have h := weighted_pair_identity p x y
  linarith only [h, sq_nonneg ((p+1)*x+(p-1)*y)]

theorem scalar_tradeoff (q V E X a b : ℝ)
    (hc : a ≤ (100/3)*V) (he : b ≤ 2*X^2*E)
    (hq : q ≤ 2*a+2*b) :
    q ≤ (200/3)*V+4*X^2*E := by
  calc
    q ≤ 2*a+2*b := hq
    _ ≤ 2*((100/3)*V)+2*(2*X^2*E) :=
      add_le_add (mul_le_mul_of_nonneg_left hc (by norm_num))
        (mul_le_mul_of_nonneg_left he (by norm_num))
    _ = (200/3)*V+4*X^2*E := by ring

end Research043

#print axioms Research043.weighted_pair_identity
#print axioms Research043.weighted_pair_nonnegative
#print axioms Research043.scalar_tradeoff
