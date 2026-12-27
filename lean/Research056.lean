import Mathlib

namespace Research056

-- Scalar algebra only. Not compiled or kernel checked in this run.
theorem variance_threshold (a b c n : ℝ)
    (hb : 0 < b) (hn : 0 < 2*n-1) :
    a*c/b^2 - 1 ≤ 2/(2*n-1) ↔
      (2*n-1)*(a*c) ≤ (2*n+1)*b^2 := by
  have hb2 : 0 < b^2 := by positivity
  constructor
  · intro h
    have h1 : a*c/b^2 ≤ (2*n+1)/(2*n-1) := by
      calc
        a*c/b^2 ≤ 2/(2*n-1)+1 := by linarith
        _ = (2*n+1)/(2*n-1) := by field_simp [ne_of_gt hn] <;> ring
    exact (div_le_div_iff₀ hb2 hn).mp h1 |> fun h2 => by nlinarith
  · intro h
    have h1 : a*c/b^2 ≤ (2*n+1)/(2*n-1) :=
      (div_le_div_iff₀ hb2 hn).mpr (by nlinarith)
    have h2 : (2*n+1)/(2*n-1) = 2/(2*n-1)+1 := by
      field_simp [ne_of_gt hn] <;> ring
    rw [h2] at h1
    linarith

end Research056
#print axioms Research056.variance_threshold
