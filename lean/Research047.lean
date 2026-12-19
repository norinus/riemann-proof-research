import Mathlib
set_option warningAsError true
namespace Research047
theorem repair_coefficient_bound (S D H E K : ℝ)
    (hD : 0 ≤ D) (hH : 0 ≤ H) (hE : 0 ≤ E) (hK : 0 ≤ K)
    (hS : S^2 ≤ D*H) (hd : D ≤ 5*E) (hh : H ≤ 5*K) :
    S^2 ≤ 25*K*E := by
  calc
    S^2 ≤ D*H := hS
    _ ≤ (5*E)*(5*K) := mul_le_mul hd hh hH (by positivity)
    _ = 25*K*E := by ring
theorem extension_energy (E B D t : ℝ) :
    (E-2*t*B+t^2*D)*D - (E*D-B^2) = (D*t-B)^2 := by ring
end Research047
#print axioms Research047.repair_coefficient_bound
#print axioms Research047.extension_energy
