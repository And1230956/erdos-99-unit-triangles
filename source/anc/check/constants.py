"""Exact auxiliary checks for the reciprocal-mode cochains. Python 3."""
from fractions import Fraction as Q
from math import factorial as fac, comb

assert __debug__
def arctan(n):
    p = [Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(33)]
    return sum(p[:-1]), sum(p)

a, b = arctan(5)
c, d = arctan(239)
pi0, pi1 = 16*a-4*d, 16*b-4*c
S = 2**55
p0 = 113187804032455044
b0 = 31201853486215849
h0 = 130698018254241056
assert p0 < pi0*S < pi1*S < p0+1
assert b0**2 < Q(3,4)*S*S < (b0+1)**2
assert h0**2 < Q(4,3)*(pi0*S)**2 < Q(4,3)*(pi1*S)**2 < (h0+1)**2
assert (h0+1)*100 < 363*S
assert Q(4,5)**21 / fac(21) < Q(1,S)
assert Q(3,5)**20 / fac(21) < Q(1,S)
print("Dyadic bounds and trigonometric tails passed.")

