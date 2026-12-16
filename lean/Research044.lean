import Mathlib

set_option warningAsError true

namespace Research044

-- Algebraic implications only; analytic hypotheses are not formalized here.
theorem squarefree_tradeoff (Q S V E X : ℝ)
    (hs : S^2 ≤ (500/3)*V*X)
    (hd : (Q-S)^2 ≤ 5*E*X^3) :
    Q^2 ≤ (1000/3)*V*X + 10*E*X^3 := by
  nlinarith [sq_nonneg (2*S-Q)]

theorem rate_constant :
    (3/1000 : ℚ)*(9/500)*((3/5)^2-10*(9/500)) =
      243/25000000 := by
  norm_num

end Research044

#print axioms Research044.squarefree_tradeoff
#print axioms Research044.rate_constant
