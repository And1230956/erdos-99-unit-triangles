"""Recompute every entry of the face derivative certificate independently.

Run python3 -B boxes.py. All comparisons use integer or rational arithmetic.
The original coefficient routines are imported for comparison only.
The alternative formulas include direct cotangent derivative polynomials,
finite differences on affine angles, and explicit powers of the phase series.
"""
from bisect import bisect_left
from collections import Counter
import sys
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial
from hashlib import sha256
from independent import (S, PI, SQ3, Box, CERT, ROOT, ceildiv, highroot,
                         sqrtpos, pole_check, fourier_check, cheb_check)

assert __debug__
DEPENDENT_FACTOR = "--tight-powers" in sys.argv
E = 10**80
assert S % E == 0
L = Q(1, 3)
KNOTS = [S*(160**2-(160-i)**2)//160**2 for i in range(161)]
assert S % 160**2 == 0


def small(x):
    return ceildiv(x, S//E)


def rational(x):
    return Box(x.numerator)/x.denominator


def hull(x, y):
    return Box(min(x.a,y.a), max(x.b,y.b))


def meet(a, b, c):
    return [Box(max(x.a,y.a,z.a),min(x.b,y.b,z.b)) for x,y,z in zip(a,b,c)]


@cache
def sincos(q):
    # Sum the Taylor series forward. Bound the alternating remainder.
    z = PI*rational(q)
    assert 0 <= z.a and z.b < 3*S
    assert 3**150*S < factorial(150)
    assert 3**151*S < factorial(151)
    zz = -z*z
    t = s = z
    w = c = Box(1)
    for j in range(1, 75):
        t = t*zz/(2*j*(2*j+1))
        w = w*zz/(2*j*(2*j-1))
        s += t
        c += w
    return s.inflate(1), c.inflate(1)


@cache
def ranges(lo, hi):
    assert 0 <= lo <= hi <= Q(2,3)
    s, c = sincos(lo)
    t, d = sincos(hi)
    sh = S if lo <= Q(1,2) <= hi else min(S,max(s.b,t.b))
    return Box(max(0,min(s.a,t.a)),sh), Box(max(-S,d.a),min(S,c.b))


def power(x, j):
    if j == 0:
        return Box(1)
    lo, hi = sorted((x.a**j,x.b**j))
    if x.a < 0 < x.b:
        if DEPENDENT_FACTOR:
            if j % 2 == 0:
                lo = 0
        else:
            # Compare against natural interval multiplication by optimizing
            # over independent endpoints in each of the j factors.
            products = [x.a**r*x.b**(j-r) for r in range(j+1)]
            lo, hi = min(products),max(products)
    return Box(lo//(S**(j-1)), ceildiv(hi,S**(j-1)))


def angle_series(lo, hi, deriv):
    s, c = ranges(lo, hi)
    sine, cosine = [], []
    for j in range(9):
        p = power(deriv,j)/factorial(j)
        sign = (-1)**(j//2)
        sine.append(sign*p*(c if j%2 else s))
        cosine.append(sign*p*(-s if j%2 else c))
    return sine, cosine


def series_product(a, b):
    return [sum((a[r]*b[n-r] for r in range(n+1)),Box(0)) for n in range(9)]


def series_sum(a,b,minus=False):
    return [x-y if minus else x+y for x,y in zip(a,b)]


@cache
def radius_endpoint(a):
    # (-d/da)^j R = R P_j(cot a), P_{j+1}=X P_j+(1+X^2)P'_j.
    # Use the explicit recurrence in place of series inversion.
    s,c = sincos(a)
    R = Box(1)/(2*s)
    ct = c/s
    polynomial = [1]
    answer = []
    for j in range(9):
        v = Box(0)
        for coeff in reversed(polynomial):
            v = v*ct+coeff
        answer.append(R*v/factorial(j))
        new = [0]*(len(polynomial)+1)
        for r,coeff in enumerate(polynomial):
            new[r+1] += (r+1)*coeff
            if r:
                new[r-1] += r*coeff
        polynomial = new
    return answer


def radius(a,b,axis):
    out = []
    for j,(lo,hi) in enumerate(zip(radius_endpoint(b),radius_endpoint(a))):
        if axis and j:
            out.append(Box(0))
        else:
            out.append(Box(lo.a,min(S,hi.b) if j == 0 else hi.b)*(-1)**j)
    return out


@cache
def angles(a,x,y,t):
    # Angles expressed in turns of pi.
    d = (1-x)*(L-a)
    A = L-d
    B = L-(1-Q(3,2)*y)*d
    C = L+(2-Q(3,2)*y)*d
    assert A+B+C == 1
    return ((A,t+1-B),(B,t+1+A),(C,t))


@cache
def corner(a,x,y):
    # Each of the eight individual slope entries is a finite difference
    # along the corresponding axis. No symbolic slope formulas are reused.
    p = (a,x,y,Q(0))
    initial = angles(*p)
    slopes = []
    for i in range(4):
        q = list(p)
        q[i] += 1
        end = angles(*q)
        slopes.append([(z-u,w-v) for (u,v),(z,w) in zip(initial,end)])
    return tuple((u,tuple(ds)) for (u,v),ds in zip(initial,zip(*slopes)))


def maxima(x):
    return [small(v.absmax()) for v in x]


def conv(a,b):
    return [ceildiv(sum(a[k]*b[n-k] for k in range(n+1)),E) for n in range(9)]


def shifted_powers(coeff):
    # Rows begin at order r, so each power of the increment omits its
    # exact leading r zeros. Stop when all subsequent powers vanish.
    yield [E]
    if not any(coeff[1:]):
        return
    prev = [E]
    for r in range(1,9):
        prev = [ceildiv(sum(prev[k]*coeff[n+1-k] for k in range(min(n+1,len(prev)))),E)
                for n in range(9-r)]
        yield prev


def signed_extremes(xs, factor):
    return factor*hull(rational(min(xs)),rational(max(xs)))


def phase_enclosure(R, v, cos_max, sin_max, slopes, factor, angular):
    # Use v exp(i delta theta). The other bound applies product-to-sum
    # and even/odd grouping before multiplying the series by R.
    u = max(abs(a) for a,w in slopes)
    w = max(abs(w) for a,w in slopes)
    powers = [power(angular,n)/factorial(n)*(-1)**(n//2) for n in range(9)]
    direct, split = [], []
    for n in range(9):
        re = sum((v[n-r]*powers[r] for r in range(0,n+1,2)),Box(0))
        im = sum((v[n-r]*powers[r] for r in range(1,n+1,2)),Box(0))
        direct.append(small(highroot(re.absmax()**2+im.absmax()**2)))
        corner = max((abs(a+b)**n + abs(a-b)**n)/2 for a,b in slopes)
        # Form the even and odd binomial sums by two evaluations.
        even = ((w+u)**n+(w-u)**n)/2
        odd = ((w+u)**n-(w-u)**n)/2
        loc = highroot(ceildiv(even.numerator*cos_max,even.denominator)**2+
                       ceildiv(odd.numerator*sin_max,odd.denominator)**2)
        bound = min(loc,rational(corner).b)
        split.append(ceildiv(bound*power(factor,n).b*E, S*S*factorial(n)))
    return [min(x,y) for x,y in zip(direct,conv(maxima(R), split))]


def shape(a,b,R,edge,axis):
    angles_here = [v for v,_ in edge]
    slopes = [ds[axis] for _,ds in edge]
    p = [ds[0][0] for _,ds in edge]
    assert min(p)>=-2 and max(p)<=1
    factor = PI if axis in (1,2) else Box(1)
    nu = signed_extremes([u for u,w in slopes], factor)
    theta = signed_extremes([w for u,w in slopes], factor)
    lo,hi = min(angles_here),max(angles_here)
    sn,cs = angle_series(lo,hi,nu)
    r = series_product(sn,R)
    v = series_product(cs,R)
    if axis == 0:
        # Recover both endpoint representations. Derive h1,h2 as
        # differences of angles evaluated at the original corners.
        h1 = [(1-slope)*(L-end) for slope,end in product(p,(a,b))]
        h2 = [(2+slope)*(L-end) for slope,end in product(p,(a,b))]
        s1,c1 = angle_series(min(h1),max(h1),nu-1)
        s2,c2 = angle_series(min(h2),max(h2),-nu-2)
        sa,ca = angle_series(a,b,Box(1))
        cot2 = series_product(R,ca)
        f = series_sum(R,sa,True)
        r1 = series_sum([x/2 for x in c1],series_product(s1,cot2))
        v1 = series_sum(series_product(c1,cot2),[x/2 for x in s1],True)
        r2 = series_sum(series_product(ca,c2),series_product(f,s2))
        v2 = series_sum(series_product(ca,s2),series_product(f,c2),True)
        r = meet(r,r1,r2)
        v = meet(v,v1,v2)
    # The maximum over the lambda interval at fixed p is at its left endpoint.
    rays = [L-slope*(L-a) for slope in p]
    smax = ranges(min(rays),max(rays))[0]*R[0]
    local_index = bisect_left(KNOTS,min(S,smax.b))
    assert 1 <= local_index <= 160
    phase = phase_enclosure(R,v,cs[0].absmax(),sn[0].absmax(),slopes,factor,theta)
    return local_index,maxima(r),phase,nu.absmax(),theta.absmax()


def exp_coeff(x):
    return [ceildiv(E*x**j, S**j*factorial(j)) for j in range(9)]


@cache
def phase_constants(g):
    return exp_coeff((4*PI*sqrtpos(g)/SQ3).b)


def all_phases(h):
    # Bound the coefficient of each explicit power of the phase increment.
    # The original implementation instead uses coupled differential recurrences.
    p = list(shifted_powers(h))
    out = {0:[E]+[0]*8}
    for g in [1,3,4,7]:
        constants = phase_constants(g)
        ee, oo = [0]*9, [0]*9
        for r, row in enumerate(p):
            t = oo if r%2 else ee
            for n,x in enumerate(row,r):
                t[n] += x*constants[r]
        out[g] = [ceildiv(highroot(u*u+w*w),E) for u,w in zip(ee,oo)]
    return out


class Moment:
    def __init__(self, modes, bounds):
        self.data = [(d, [small(x) for x in row]) for d,row in modes[0].items()]
        self.tail = small(modes[1])
        self.bounds = bounds

    @cache
    def at(self,index,joint):
        # joint[r][n][i] uses powers |f|^i d^(n-i) and Chebyshev order r.
        # local[r][i] uses just |f|^i and Chebyshev order r.
        out = []
        for r in range(9):
            coefficients = [(d,ms,self.bounds[d,index][r]) for d,ms in self.data if d>=r]
            row = []
            for n in range(9-r):
                def evaluate(i):
                    return self.tail + ceildiv(sum(m[i]*d**(n-i)*b for d,m,b in coefficients),S)
                row.append([evaluate(i) for i in range(n+1)] if joint else evaluate(n))
            out.append(row)
        return out


def amplitude(shell,gi,li,pr,ps,angles,theta,axis):
    joint = shell.at(gi,True)
    all_terms = [0]*9
    for r, p in enumerate(pr):
        for n, vs in enumerate(joint[r]):
            val = sum(u*v for u,v in zip(vs,angles[n]))
            if not val:
                continue
            for k, coeff in enumerate(p[:9-r-n],n+r):
                all_terms[k] += val*coeff
    ans = [ceildiv(x,E*E) for x in all_terms]
    if axis == 3:
        return ans
    local = shell.at(li,False)
    alt = [0]*9
    for r,p in enumerate(ps):
        for n, v in enumerate(local[r]):
            if not theta[n]:
                continue
            val = v*theta[n]
            for k,coeff in enumerate(p[:9-r-n],n+r):
                alt[k] += val*coeff
    return [min(v,ceildiv(w,E*E)) for v,w in zip(ans,alt)]


def cells():
    assert sha256((ROOT/"data.json").read_bytes()).hexdigest() == CERT["data_sha256"]
    assert CERT["parts_axy"] == [16,8,4] and CERT["order"] == 8
    assert CERT["scale"] == 10**6 and CERT["area_factor_milli"] == 1010
    assert len(CERT['boxes']) == 512
    poles = fourier_check()
    cheb = cheb_check()
    shells = {a:{g:Moment(terms,cheb) for g,terms in row.items()} for a,row in poles.items()}
    count = exact = maxgap = 0
    deltas = Counter()
    extrema = [0]*4
    for i,j,k in product(range(16),range(8),range(4)):
        a,b = Q(16+i,96),Q(17+i,96)
        xy = [(a,b),(Q(j,8),Q(j+1,8)),(Q(k,4),Q(k+1,4))]
        raw = [corner(*p) for p in product(*xy)]
        edges = list(zip(*raw))
        box = CERT['boxes'][f'{i},{j},{k}']
        for axis in range(4):
            R = radius(a,b,axis)
            pr = list(shifted_powers(maxima(R)))
            R2 = conv(maxima(R),maxima(R))
            gi = bisect_left(KNOTS,R[0].b)
            assert 1 <= gi <= 160
            total = {(calib,r):0 for calib in ['0','1'] for r in (8,)}
            for edge in edges:
                li, ds, h, nu, theta = shape(a,b,R,edge,axis)
                area = conv(R2,exp_coeff(2*nu))
                U, W = exp_coeff(nu),exp_coeff(theta)
                angles = [[ceildiv(W[i]*U[n-i],E) for i in range(n+1)] for n in range(9)]
                phases = all_phases(h)
                ps = list(shifted_powers(ds))
                for calib,s in shells.items():
                    for r in (8,):
                        total[calib,r] += ceildiv(101*area[r],200)
                    for g,mom in s.items():
                        q = amplitude(mom,gi,li,pr,ps,angles,W,axis)
                        for r in (8,):
                            total[calib,r] += ceildiv(sum(w*y for w,y in zip(q,phases[g][r::-1])),E)
            for (calib,r), v in total.items():
                got = ceildiv(v*10**6,E)
                bound = box[calib][axis]
                assert got <= bound, ((i,j,k),calib,r,axis,got,bound)
                if got != bound:
                    deltas[(k,axis)] += 1
                count += 1
                exact += int(got == bound)
                maxgap = max(maxgap,bound-got)
                extrema[axis] = max(extrema[axis],bound)
        if j == 7 and k == 3:
            print(f"Verified {(i+1)*32}/512 boxes, {exact}/{count} rounded entries identical",flush=True)
    assert extrema == CERT["global"]
    print("Entries with strictly smaller alternative bounds by (y cell, axis)", dict(deltas))
    assert count == 4096
    print(f"Passed {count} independent cell bounds, maximum excess of certificate {maxgap} units of 10^-6")
    print(f"Maximum eighth-order entries rounded upward {[ceildiv(v,10**6) for v in extrema]}")


if __name__ == "__main__":
    pole_check()
    cells()
