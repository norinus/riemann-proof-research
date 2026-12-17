import Mathlib

set_option warningAsError true

namespace Research045

theorem block_mass (m k : ℝ) (hm : m ≠ 0) (hk : k ≠ 0)
    (hk1 : k + 1 ≠ 0) :
    1 / (m*k) - 1 / (m*(k+1)) = 1 / (m*k*(k+1)) := by
  field_simp [hm, hk, hk1]
  <;> ring

theorem damped_energy_identity (E B D t : ℝ) :
    (E - 2*t*B + t^2*D)*D -
      (E*D - B^2) = (D*t-B)^2 := by
  ring

end Research045

#print axioms Research045.block_mass
#print axioms Research045.damped_energy_identity
