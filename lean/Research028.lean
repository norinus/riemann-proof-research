import Mathlib

/-! Research 028: algebraic implication only.
DRAFT, not compiled: the local environment has no Lean/lake.
The number-theoretic dual certificate is not formalized here. -/

namespace Research028

theorem coarse_mass_barrier (K S R D E : ℝ)
    (hK : 0 < K) (hE : 0 ≤ E)
    (hGap : K / 6 ≤ S - R)
    (hDual : (S - R)^2 ≤ D * E)
    (hD : D ≤ K^2 * (4*K+1)) :
    1 ≤ 36*(4*K+1)*E := by
  have h1 : 0 ≤ S - R - K/6 := by linarith
  have h2 : 0 ≤ S - R + K/6 := by linarith
  have hs : (K/6)^2 ≤ (S-R)^2 := by
    nlinarith [mul_nonneg h1 h2]
  have h3 := mul_le_mul_of_nonneg_right hD hE
  have h4 : (K/6)^2 ≤ K^2 * (4*K+1) * E :=
    hs.trans (hDual.trans h3)
  have h5 : K^2 * 1 ≤ K^2 * (36*(4*K+1)*E) := by
    nlinarith only [h4]
  exact (mul_le_mul_left (sq_pos_of_pos hK)).mp h5

#print axioms coarse_mass_barrier

end Research028
