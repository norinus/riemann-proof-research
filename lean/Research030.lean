import Mathlib

/-! Research 030: scalar square-completion only.
DRAFT, not compiled. Finite matrix and infinite error arguments not formalized. -/
namespace Research030

theorem prime_scalar_completion (a S : ℝ) :
    (1 + S) * (a^2 + S*(1-a)^2) - S =
      ((1+S)*a-S)^2 := by ring

theorem prime_scalar_lower (a S : ℝ) :
    S ≤ (1 + S) * (a^2 + S*(1-a)^2) := by
  have h := prime_scalar_completion a S
  linarith [sq_nonneg ((1+S)*a-S)]

#print axioms prime_scalar_lower

end Research030
