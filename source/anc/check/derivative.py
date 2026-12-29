#!/usr/bin/env python3
"""Certified majorants for the pure partials of the triangle torus expression.

All calculations affecting the certificate use integer arithmetic. Run here
with assertions enabled. See ../derivative.tex for the formulas and hypotheses.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt, factorial, comb
from pathlib import Path
import hashlib
import json

if not __debug__:
    raise RuntimeError("Assertions are required for certification")

D = 10**65
N = 100             # sample size 2N, truncate |m|+|n| below N
M = 8               # maximum derivative order
FAC = [factorial(j) for j in range(M+1)]
ROOT = Path(__file__).resolve().parent


def up(p, q):
    assert q > 0
    return -(-p // q)


def usqrt(n):
    a = isqrt(n)
    return a + (a*a < n)


def mul(a, b):
    return up(a*b, D)


def powers(a):
    p = [D]
    for _ in range(M):
        p.append(mul(p[-1], a))
    return p


class I:
    """Fixed point interval, one argument is an exact integer in real units."""
    __slots__ = "l", "h"

    def __init__(self, l, h=None):
        if h is None:
            l = h = l*D
        assert type(l) is int and type(h) is int and l <= h
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        if type(other) is int:
            other = I(other)
        return I(self.l+other.l, self.h+other.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if type(other) is int:
            return I(self.l*other, self.h*other) if other >= 0 else (-self)*(-other)
        p = self.l*other.l, self.l*other.h, self.h*other.l, self.h*other.h
        return I(min(p)//D, up(max(p), D))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int:
            assert other > 0
            return I(self.l//other, up(self.h, other))
        if other.h < 0:
            return (-self)/(-other)
        assert other.l > 0
        return self*I(D*D//other.h, up(D*D, other.l))

    def sqrt(self):
        return I(isqrt(self.l*D), usqrt(self.h*D))

    def mag(self):
        return max(-self.l, self.h)


def rational(x):
    return I(x.numerator)/x.denominator


def arctan_inv(n):
    v, r = I(0), I(1)/n
    for j in range(60):
        v = v + r/(2*j+1)
        r = -r/(n*n)
    return I(v.l, v.h+(r/121).h)


PI = 16*arctan_inv(5) - 4*arctan_inv(239)
B = I(3).sqrt()/2


class Z:
    """Complex rectangle."""
    __slots__ = 'x', 'y'

    def __init__(self, x=0, y=0):
        self.x = I(x) if type(x) is int else x
        self.y = I(y) if type(y) is int else y

    def __neg__(self):
        return Z(-self.x, -self.y)

    def __add__(self, v):
        return Z(self.x+v.x, self.y+v.y)

    def __sub__(self, v):
        return self+(-v)

    def __mul__(self, v):
        if type(v) is Z:
            return Z(self.x*v.x-self.y*v.y, self.x*v.y+self.y*v.x)
        return Z(self.x*v, self.y*v)

    def __truediv__(self, v):
        return Z(self.x/v, self.y/v)

    def conj(self):
        return Z(self.x, -self.y)

    def mag(self):
        return usqrt(self.x.mag()**2+self.y.mag()**2)


II = Z(0, 1)


@cache
def kappa(g):
    h = PI*I(g).sqrt()/B
    assert 3*D < h.l <= h.h < 10*D
    return h



def sincos(z):
    # |z|<=10. Degrees 135 and 134. Enclose the alternating tails.
    assert z.mag()<=10*D and all(10**j*D<factorial(j) for j in [136,137])
    a, b, u = I(1), I(1), -z*z
    for j in range(67,0,-1):
        a = 1 + u*a/(2*j*(2*j+1))
        b = 1 + u*b/(2*j*(2*j-1))
    return z*a+I(-1,1), b+I(-1,1)


@cache
def trig(q):
    return sincos(PI*rational(q))


@cache
def root(j):
    s,c = trig(F(j,2*N))
    return Z(c,s)


def fourier(values,parity):
    """Shifted trapezoid coefficients at odd or even frequencies."""
    assert len(values)==2*N and parity in (0,1)
    result = {}
    for m in range(-N+parity,N,2):
        a = Z()
        for j,v in enumerate(values):
            a = a+v*root((-m*(2*j+1))%(4*N))
        result[m] = a
    return result


def transform(values,parity):
    return {m:up(a.mag(),2*N) for m,a in fourier(values,parity).items()}


@cache
def rays(k,l):
    g = k*k+k*l+l*l
    E = Z(I(2*k+l)/2,B*l)/I(g).sqrt()
    U, V = [], []
    for n in range(1,4*N,2):
        z = root(n)
        t = (E.conj()*z).y
        sn,cs = sincos(kappa(g)*t)
        u = root(3*n%(4*N))
        U.append(3*u.x*sn/(kappa(g)*u.y))
        V.append(Z(cs))
    return U,transform(V,0)


def radial(sheet,r,a,b):
    """W1 and W2 in the T_1,T_3,T_5,T_7 basis."""
    for d,c in enumerate([(a+b)*2,(a+b)*2,(a+b/3)*2,b*4/3]):
        sheet[abs(r),2*d+1] += c.mag()


def angular_wave(k,l,c):
    row=defaultdict(int)
    U,V = rays(k,l)
    A=[]  # Samples of the corrected first ray at the odd multiples of pi/(2*N).
    for j,u in enumerate(U):
        p=root(6*(2*j+1)%(4*N))
        A.append((c[0]+c[1]*(p.x-1)+c[2]*p.y)*u)
    for m,x in transform(A,1).items():
        for n,y in V.items():
            if abs(m)+abs(n)<N:
                row[abs(m+n),abs(m-n)] += 2*mul(x,y)
    return row


def waves(data):
    """The tables contain sums of absolute amplitudes for (|frequency|, degree)
    after expanding in edge angle and half-length. The Taylor error for
    the omitted and aliased modes is added in Shell.table.
    """
    assert D%10**8==0 and D%(GRID*GRID)==0
    assert data["scale"]==10**10 and len(data["waves"])==15
    # For one ray product the weighted tail and alias error, including both assignments.
    assert (272**41 < 10**18*100**41 and (2+2*8**6)<10**6)
    assert 32*N*(N+1)**16*10**44*15*10**8 < 8**N
    assert (N+2)**16 < 4*N*(N+1)**15
    sheets=defaultdict(lambda:defaultdict(int))
    for k,l,co,si in data["waves"]:
        assert len(co)==len(si)==9 and type(k) is type(l) is int
        assert all(type(n) is int for n in co+si)
        c = [Z(x,-y)/data["scale"] for x,y in zip(co,si)]
        assert max(z.mag() for z in c)<=D
        g = k*k+k*l+l*l
        row = sheets[g]
        for pair,value in angular_wave(k,l,c).items():
            row[pair] += value
        for sign in [1,-1]:
            z=II*sign
            radial(row,1,(c[3]-z*c[4])/2+(c[5]+z*c[6])/4,(c[7]-z*c[8])/2)
            radial(row,3,(c[5]-z*c[6])/4,Z())
    assert len(data["spin"])==5
    for j,(u,v) in enumerate(data["spin"],-2):
        assert type(u) is type(v) is int
        radial(sheets[0],1+6*j,Z(u)/data["scale"],Z(v)/data["scale"])
    return sheets

def moments(coeff):
    """Sum by degree and power of the absolute orientation mode."""
    s = defaultdict(lambda: [0]*(M+1))
    for (f, d), v in coeff.items():
        p = s[d]
        for j in range(M+1):
            p[j] += v
            v *= f
    return s


CHEB_MAX = N-1
GRID = 160

def grid_index(rho):
    # Smallest j so that rho <= 1-(1-j/GRID)^2.
    assert 0 <= rho <= D
    return GRID-isqrt(((D-rho)*GRID**2)//D)


@cache
def cheb_grid():
    # Exact integer coefficients of L^d T_d((X+Z z)/L), |z| <= 1.
    L = 2*GRID**2
    out = {d:[[0]*(M+1)] for d in range(1, CHEB_MAX+1, 2)}
    for j in range(1, GRID+1):
        a, b = GRID**2-(GRID-j+1)**2, GRID**2-(GRID-j)**2
        X, Z0 = a+b, b-a
        prev, cur = [1], [X, Z0]
        for d in range(1, CHEB_MAX+1):
            if d % 2:
                row = [D]
                for r in range(1, M+1):
                    if r > d:
                        row.append(0)
                        continue
                    u = sum(comb(s, r)*abs(cur[s]) for s in range(r, d+1))
                    row.append(up(u*D, L**(d-r)*Z0**r))
                old = out[d][-1]
                out[d].append([max(u,v) for u,v in zip(row, old)])
            nxt = [0]*(d+2)
            for u, c in enumerate(cur):
                nxt[u] += 2*X*c
                nxt[u+1] += 2*Z0*c
            for u, c in enumerate(prev):
                nxt[u] -= L*L*c
            prev, cur = cur, nxt
    return out



class Shell:
    def __init__(self,g,sheet):
        self.g,self.mom = g,moments(sheet)

    @cache
    def table(self,h):
        error = D//10**8 if self.g else 0
        out = [[error]*(M+1-r) for r in range(M+1)]
        for d,H in self.mom.items():
            for r,v in enumerate(cheb_grid()[d][h]):
                for i in range(M+1-r):
                    out[r][i] += mul(H[i],v)
        return out


def convolution(a, b):
    return [up(sum(a[k-j]*b[j] for j in range(k+1)), D) for k in range(M+1)]


def r_powers(R):
    # R(z)-R(0) raised to powers 0 to M.
    p = [[D]+[0]*M]
    delta = (0,)+R[1:]
    if any(delta):
        for _ in range(M):
            p.append(convolution(p[-1], delta))
    return p


def exponential(a):
    # exp(i F), with real F. Even and odd powers bound the two components.
    c, s = [D], [0]
    for k in range(1, M+1):
        c.append(up(sum(j*a[j]*s[k-j] for j in range(1, k+1)), k*D))
        s.append(up(sum(j*a[j]*c[k-j] for j in range(1, k+1)), k*D))
    return [usqrt(u*u+v*v) for u, v in zip(c, s)]


def triple(a, x, y):
    # a, A, B, C in multiples of pi. Slopes are pure, in a, x, y, t units.
    L = F(1, 3)
    A = a+(L-a)*x
    B0 = A+F(3, 2)*(L-A)*y
    C = 1-A-B0
    dA = (1-x, L-a, F(0), F(0))
    dB = ((1-x)*(1-F(3, 2)*y), (L-a)*(1-F(3, 2)*y), F(3, 2)*(L-A), F(0))
    dC = tuple(-u-v for u, v in zip(dA, dB))
    return [(A, dA, (-dB[0], -dB[1], -dB[2], F(1))),
            (B0, dB, (dA[0], dA[1], dA[2], F(1))),
            (C, dC, (F(0), F(0), F(0), F(1)))]


def geometry(parts, index):
    na, nx, ny = parts
    ia, ix, iy = index
    aa = [F(na+ia+i, 6*na) for i in range(2)]
    xx = [F(ix+i, nx) for i in range(2)]
    yy = [F(iy+i, ny) for i in range(2)]
    allcorners = [triple(a, x, y) for a, x, y in product(aa, xx, yy)]
    return list(zip(*allcorners))


def interval_slope(items, factor):
    return I(rational(min(items)).l, rational(max(items)).h)*factor


def interval_product(a, b):
    return [sum((a[k-j]*b[j] for j in range(k+1)), I(0)) for k in range(M+1)]


def trig_range(lo, hi):
    assert 0 <= lo <= hi <= F(2,3)
    sl, cl = trig(lo)
    sh, ch = trig(hi)
    mx = D if lo <= F(1,2) <= hi else max(sl.h, sh.h)
    return I(min(sl.l, sh.l), mx), I(ch.l, cl.h)


def trig_series(lo, hi, slope):
    s, c = trig_range(lo, hi)
    sp = [I(1)]
    for j in range(1, M+1):
        sp.append(sp[-1]*slope/j)
    ct = [s, c, -s, -c]
    return tuple([u*ct[(h+j)%4] for j, u in enumerate(sp)] for h in (0, 1))



def radius(a,b,axis):
    # Invert 2 sin(lambda+z) along the lambda axis.
    sin,_ = trig_series(a,b,I(1 if axis==0 else 0))
    R = [I(1)/(sin[0]*2)]
    R[0]=I(R[0].l,min(D,R[0].h))
    for j in range(1,M+1):
        R.append(-2*R[0]*sum((sin[k]*R[j-k] for k in range(1,j+1)),I(0)))
    return R


def direct_angular(tab, rpow, theta):
    # Expand in the half-length and orientation at the evaluation point.
    out = [0]*(M+1)
    for r, pw in enumerate(rpow):
        for i, v in enumerate(tab[r]):
            a = v*theta[i]
            for j in range(r, M+1-i):
                out[i+j] += a*pw[j]
    return [up(v,D**2) for v in out]



def cell(tables,index):
    # Enclose every pure order-eight Taylor coefficient using univariate
    # products at real centers. No differentiation of the split angle.
    parts=(16,8,4)
    corners=geometry(parts,index)
    a=F(16+index[0],96)
    results={key:[0]*4 for key in tables}
    for axis in range(4):
        R=radius(a,a+F(1,96),axis)
        R2=interval_product(R,R)
        for edge in corners:
            angles,snu,sth=zip(*edge)
            units=PI if axis in [1,2] else I(1)
            p=interval_slope([v[axis] for v in snu],units)
            t=interval_slope([v[axis] for v in sth],units)
            sn,cs=trig_series(min(angles),max(angles),p)
            s,v=interval_product(R,sn),interval_product(R,cs)
            h=grid_index(min(D,s[0].h))
            ps=r_powers(tuple(x.mag() for x in s))
            theta=[up(x,FAC[i]) for i,x in enumerate(powers(t.mag()))]
            # Bound v exp(i theta) termwise. Constant rotation omitted.
            phase=[]
            for j in range(M+1):
                re,im=[sum(v[j-k].mag()*theta[k] for k in range(offset,j+1,2))
                       for offset in [0,1]]
                phase.append(up(usqrt(re*re+im*im),D))
            area = convolution([x.mag() for x in R2],[up(w,FAC[i]) for i,w in enumerate(powers(2*p.mag()))])
            expo={0:[D]+[0]*M}
            for key,shells in tables.items():
                results[key][axis]+=up(101*area[M],200)
                for shell in shells:
                    g=shell.g
                    if g not in expo:
                        expo[g]=exponential([mul(x,2*kappa(g).h) for x in phase])
                    amp=direct_angular(shell.table(h),ps,theta)
                    results[key][axis]+=convolution(amp,expo[g])[M]
    return results


def certificate():
    raw=(ROOT/'data.json').read_bytes()
    tables={k:[Shell(g,r) for g,r in waves(data).items()] for k,data in json.loads(raw).items()}
    assert set(tables)=={"0","1"}
    print("Fourier samples enclosed.",flush=True)
    scale=10**6
    out={'data_sha256':hashlib.sha256(raw).hexdigest(),'parts_axy':[16,8,4],
         'scale':scale,'order':8,'area_factor_milli':1010,'boxes':{}}
    maxima=[0]*4
    for index in product(range(16),range(8),range(4)):
        values=cell(tables,index)
        box=out["boxes"][','.join(map(str,index))]={}
        for key,v in values.items():
            box[key]=[up(x*scale,D) for x in v]
            maxima=list(map(max,maxima,box[key]))
    out["global"]=maxima
    return out


if __name__=="__main__":
    out=certificate()
    print("Maximum bounds in units of 10^-6",out["global"])
    (ROOT/'regenerated.json').write_text(json.dumps(out,indent=1)+'\n')
