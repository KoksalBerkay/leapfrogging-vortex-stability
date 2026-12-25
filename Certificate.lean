import Std

open Lean.Grind

namespace Leapfrog

variable {R : Type} [CommRing R]

theorem chartIdentity (h c : R) :
    1 + 4*h^2 + 4*h*c - (2*h+c)^2 = 1-c^2 := by grind

theorem diagonal (a b c d : R) (det : a*d-b*c=1) :
    a*d+b*c = 1+2*b*c := by grind

theorem traceFactor (a b c d : R) (det : a*d-b*c=1) :
    2*(a*d+b*c)+2 = 4*a*d ∧ 2*(a*d+b*c)-2 = 4*b*c := by grind

theorem tailDifference (h c : R) :
    (4*h+1-(2*h+c))^2 - (1+4*h^2+4*h*c) =
    c^2-2*c+4*h*(1-2*c) := by grind

theorem wedge (c s : R) (circle : c^2+s^2=1) :
    2*(1+c^2)*c + 2*c*s*s = 4*c := by grind

-- The first equation after clearing 10 w (w+3), with a common factor s.
theorem criticalU (w : R) :
    -4*(w+3)^2 = -(w^2+6*w-15)*(w+3) - 12*(w+3) + (w^2-9)*(w+5) := by grind

-- The second equation after clearing 80 w (w+3)^2 and substituting P = 64 s^2.
theorem criticalV (w : R) :
    let P := (25-w^2)*(w^2-9);
    -4*w*(w^2-17)*(w+5)*(w+3) - 4*P =
      ((25-w^2)*(w+3)-4*(w+5))*(w^2+6*w-15)*(w+3) - P*(w+5)*(w+3) := by
  dsimp
  grind

theorem criticalEndpoints : (5*5+6*5-15 : Int) = 40 ∧ (3*3+6*3-15 : Int)*10=3*40 := by decide
theorem cellWidths : (128 : Nat)*4=512 ∧ (64 : Nat)*4=256 := by decide

#print axioms chartIdentity
#print axioms diagonal
#print axioms traceFactor
#print axioms tailDifference
#print axioms wedge
#print axioms criticalU
#print axioms criticalV
#print axioms criticalEndpoints
#print axioms cellWidths
end Leapfrog
