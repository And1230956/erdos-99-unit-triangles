"""Probe the simultaneous singular case where two rays coincide at a pole.
This test uses direct formal Taylor jets of calibration.tex at the pole,
then descends from the angular splitting variable to the half length s.
"""
from math import factorial, comb
from fractions import Fraction as Q
from independent import (Box, DATA, S, D, ref, direct_pole, real_coeff,
                         cadd, times, norm, ZERO)

assert __debug__


def convert():
    # Let z be the square of the angle separating either ray from the edge.
    # Then s-1 = cos(sqrt(z))-1. Build the interval-free triangular system
    # for passing from a z expansion to an s-1 expansion.
    t = [Q(0)]+[Q((-1)**j,factorial(2*j)) for j in range(1,9)]
    powers = [[Q(1)]+[Q(0)]*8]
    for r in range(8):
        powers.append([sum(powers[-1][j]*t[n-j] for j in range(n+1)) for n in range(9)])
    inv = []
    for r in range(9):
        assert powers[r][r] == Q(-1,2)**r
        row = [Q(int(r==u)) for u in range(9)]
        for j in range(r):
            row = [x-powers[j][r]*a for x,a in zip(row,inv[j])]
        inv.append([x/powers[r][r] for x in row])
    # As a second check the inverse must send cos(d sqrt(z)) into the
    # expansion of T_d around 1. Compare polynomial identities in d^2.
    poly = [Q(1)]
    for r,row in enumerate(inv):
        v = [x*(-1)**j/factorial(2*j) for j,x in enumerate(row)]
        assert v == poly+[Q(0)]*(9-len(poly))
        poly = [(y-r*r*x)*2/((2*r+1)*(2*r+2)) for x,y in zip(poly+[0],[0]+poly)]
    return inv


def direct_joint(k,l,c,pole,inv):
    u,v = direct_pole(k,l,pole,16)
    # Raw derivatives of the first three angular factors at the signed pole.
    p = [c[0]]
    for r in range(1,17):
        p.append(times(c[1+r%2],6**r*(-1)**(r//2)))
    a = [cadd(*(times(p[j],comb(r,j)*u[r-j]) for j in range(r+1))) for r in range(17)]
    for i in range(9):
        raw = []
        for r in range(9-i):
            # [X^i Y^(2r)] (A(X+Y)V(X-Y)+A(X-Y)V(X+Y)).
            z = cadd(*(times(a[j+h],v[i-j+2*r-h]*(2*comb(i,j)*comb(2*r,h)*(-1)**h))
                       for j in range(i+1) for h in range(2*r+1)))
            raw.append(times(z,Box(1)/(factorial(i)*factorial(2*r))))
            # Change the second variable to s-1, retaining theta order i.
            value = cadd(*(times(w,Box(m.numerator)/m.denominator) for w,m in zip(raw,inv[r])))
            yield i,r,norm(value)


def cheb(d,r):
    p = 1
    for j in range(r):
        p *= 2*(d*d-j*j)
    assert p%factorial(2*r) == 0
    return p//factorial(2*r)


def singular():
    inv = convert()
    cnt = 0
    top = Q(0)
    for key, entry in DATA.items():
        for k,l,co,si in entry['waves']:
            c = real_coeff(co,si)
            cc = [ref.Z(x,-y)/10**10 for x,y in zip(co,si)]
            amp,tail = ref.angular_wave(k,l,cc),D//10**8
            terms = {}
            for f,d in amp:
                row = terms.setdefault(d,[0]*9)
                w = amp[f,d]
                for i in range(9):
                    row[i] += w
                    w *= f
            bound = {(i,r):(tail+sum(x[i]*cheb(d,r) for d,x in terms.items()))*(S//D)
                     for i in range(9) for r in range(9-i)}
            for pole in range(6):
                for i,r,x in direct_joint(k,l,c,pole,inv):
                    assert x*factorial(i) <= bound[i,r],(key,k,l,pole,i,r)
                    ratio = Q(x*factorial(i),bound[i,r])
                    top = max(top,ratio)
                    cnt += 1
    print("Passed the exact triangular substitution identity for orders zero through eight")
    print(f"Passed {cnt} direct mixed-derivative checks at simultaneous poles and s=1")
    print(f"Largest ratio of direct enclosure to majorant {float(top):.8g}")


if __name__ == '__main__':
    singular()
