import Init

/-!
Rational arithmetic in the interface, disk and final comparisons.
Each cost constant is an integer in units of 10^(-8).
Analytic and geometric inputs are explained in the accompanying note.
-/

namespace Margins

def U : Nat := 100000000
def bLo : Nat := 86602540
def bHi : Nat := 86602541
def qZero : Nat := 21701705
def qOne  : Nat := 21617481
def G : Nat := 20670000
def g : Nat := 20630000
def L : Nat := 21480000
def F : Nat := 41200000
def gain : Nat := 2110000
def d : Nat := 5520000
def H : Nat := 14200000

-- b = sqrt(3)/2, cos(pi/12)^2 = (1+b)/2 and M = 101/100.
theorem terminal :
    4*bLo^2 < 3*U^2 ∧ 3*U^2 < 4*bHi^2 ∧
    (100*qOne)^2 * (U+bLo) > 2*U*(101*G)^2 ∧
    100*qZero > 101*L ∧
    bHi < 2*(F+gain) ∧ bHi*F < 2*G*U ∧
    F + 140000 = 2*G ∧ g + 40000 = G ∧
    bLo*F + d*U > F*U ∧ d+H+L = F := by decide

-- On each outer interval phi is affine. A negative intercept for
-- d+H*phi makes the quotient by r increasing there.
theorem slopes :
    16*d < 19*H ∧ 32*d+19*H < 39*H ∧
    19*1+13*1 = 32 := by decide

-- Squared endpoint norms. Replace pi by 22/7 and clear denominators.
theorem disk :
    (2*d*7)^2+(22*d)^2 < (7*g)^2 ∧
    (4*7*(32*d+19*H))^2 + (19*22*H)^2 < (96*7*g)^2 ∧
    (96*7*(d+H))^2 + (13*22*H)^2 < (96*7*g)^2 := by decide

-- c = b/2 - 1/4. The last comparison is (L/U - c)^2 > 0.00101.
theorem strictGap :
    6*bHi < 4*U+4*30000000 ∧ 30000000 < 2*G ∧
    2*U < 4*bLo ∧ 2*F < bLo + U/2 ∧
    bHi < 2*L+U/2 ∧
    (2*L+U/2-bHi)^2 > 4*U*101000 := by decide

#print axioms terminal
#print axioms slopes
#print axioms disk
#print axioms strictGap

end Margins

