import Mathlib

theorem local_energy_identity (a b : ℝ) :
    2*(1-a)^2 + 12*(1-b)^2 + 14*a^2 + 72*b^2 + 24*b^2 =
    149/12 + 16*(a-1/8)^2 + 108*(b-1/9)^2 := by
  ring

theorem local_energy_minimum (a b : ℝ) :
    (149 : ℝ)/12 ≤ 2*(1-a)^2 + 12*(1-b)^2 + 14*a^2 + 72*b^2 + 24*b^2 := by
  rw [local_energy_identity]
  nlinarith [sq_nonneg (a-1/8), sq_nonneg (b-1/9)]
