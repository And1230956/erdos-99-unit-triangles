"""Independent checks of the Fourier and Chebyshev data for the face certificate.
Python 3.9+ standard library. Run with assertions and the -B option.
All comparisons use integers, including the formal jets at the six removable poles.
No generated file in the original package is modified.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import comb, factorial, isqrt
from pathlib import Path
import json
import sys

assert __debug__
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import derivative as ref

DATA = json.loads((ROOT / "data.json").read_bytes())
CERT = json.loads((ROOT / "bounds.json").read_bytes())
S = 10**150
D = 10**65
assert ref.D == D and S % D == 0 and ref.N == 100 and ref.M == 8
N = 100
WAVES = sorted({(k, l) for data in DATA.values() for k, l, _, _ in data['waves']})


def ceildiv(a, b):
    assert b > 0
    return (a+b-1)//b


def highroot(a):
    return isqrt(a-1)+1 if a else 0


class Box:
    """Independent scaled rectangular interval arithmetic on integers."""
    __slots__ = "a", "b"

    def __init__(self, a, b=None):
        if b is None:
            a = b = S*a
        assert type(a) is int and type(b) is int and a <= b
        self.a, self.b = a, b

    def __neg__(self):
        return Box(-self.b, -self.a)

    def __add__(self, other):
        if isinstance(other, int):
            return Box(self.a+S*other, self.b+S*other)
        return Box(self.a+other.a, self.b+other.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = other*self.a, other*self.b
            return Box(min(a, b), max(a, b))
        x = [u*v for u in (self.a, self.b) for v in (other.a, other.b)]
        return Box(min(x)//S, ceildiv(max(x), S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            return Box(self.a//other, ceildiv(self.b, other))
        assert other.a > 0
        return Box(self.a*S//(other.b if self.a >= 0 else other.a),
                   ceildiv(self.b*S, other.a if self.b >= 0 else other.b))

    def absmax(self):
        return max(abs(self.a), abs(self.b))

    def inflate(self, eps):
        return Box(self.a-eps, self.b+eps)

    def covers(self, x):
        return self.a <= x.a and self.b >= x.b


def lift(x):
    return Box(x.l*(S//D), x.h*(S//D))


def sqrtpos(n):
    u = n*S*S
    return Box(isqrt(u), highroot(u))


def atan_recip(n):
    # Even number of alternating summands followed by the first positive error.
    steps = 264
    t = sum((Box((-1)**j)/((2*j+1)*n**(2*j+1)) for j in range(steps)), Box(0))
    return t + Box(0, ceildiv(S, (2*steps+1)*n**(2*steps+1)))


# pi/4 = atan(1/2)+atan(1/3), since both angles are positive, below pi/4
# and the tangent of their sum is exactly one.
PI = 4*(atan_recip(2)+atan_recip(3))
SQ3 = sqrtpos(3)
H = PI/SQ3
assert lift(ref.PI).covers(PI) and lift(ref.B).covers(SQ3/2)


def lattice(a, b):
    return Box(2*a+b)/2, SQ3*b/2


def root6(n):
    return lattice(*[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)][n%6])


ZERO = Box(0), Box(0)


def conj(z):
    return z[0], -z[1]


def times(z, a):
    return z[0]*a, z[1]*a


def cmul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c


def cadd(*xs):
    return sum((x[0] for x in xs), Box(0)), sum((x[1] for x in xs), Box(0))


def norm(x):
    return highroot(x[0].absmax()**2+x[1].absmax()**2)


@cache
def bessel_core(g):
    # Compute J_n via backwards Horner evaluation in pi^2 g / 3.
    # The common factor (pi/sqrt(3))^n/n! is used with either sqrt(g)^n
    # or the exact Eisenstein integer (k+l*conjugate(zeta))^n.
    count = 110
    assert 27*25**(count+1)*S < factorial(count+1)**2
    assert max(Fraction(5**n, factorial(n)) for n in range(N+1)) < 27
    f = PI*PI*g/3
    prefactor = Box(1)
    out = []
    sqg = sqrtpos(g)
    gpow = Box(1)
    for n in range(N+1):
        value = Box(1)
        for j in range(count, 0, -1):
            value = 1-value*f/(j*(n+j))
        # The error in the reduced series before the prefactor is < 1/S.
        base = prefactor*value.inflate(1)
        real = base*gpow
        out.append((base, real))
        prefactor = prefactor*H/(n+1)
        gpow = gpow*sqg
    return out


@cache
def harmonic(k, l):
    g = k*k+k*l+l*l
    core = bessel_core(g)
    a, b = 1, 0
    jm = []
    for n in range(N+1):
        assert a*a+a*b+b*b == g**n
        jm.append(times(lattice(a, b), core[n][0]))
        a, b = (k+l)*a+l*b, k*b-l*a
    kappa = 2*PI*sqrtpos(g)/SQ3
    assert lift(ref.kappa(g)).covers(kappa)
    # Independent construction by collecting each odd Bessel term into every
    # eligible positive mode, then using the conjugation relation.
    u, v = {}, {}
    for n in range(0, N+1, 2):
        v[n] = jm[n]
        if n:
            v[-n] = conj(jm[n])
    for n in range(1, N+1, 2):
        for m in range(n, 0, -6):
            u[m] = cadd(u.get(m, ZERO), times(jm[n], 1 if m == n else 2))
    for m in list(u):
        u[m] = times(u[m], Box(3)/kappa)
        u[-m] = conj(u[m])
    return u, v


def direct_pole(k, l, pole, order):
    # Direct raw derivatives at psi=pole*pi/3. The identities
    # sin(H)'=H' cos(H), cos(H)'=-H' sin(H) avoid the Bessel expansion.
    a, b = [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)][pole]
    n = k*b-l*a
    A, B = H*(2*k*a+k*b+l*a+2*l*b), PI*n
    g = k*k+k*l+l*l
    three_over_kappa = 3*SQ3/(2*PI*sqrtpos(g))
    sign = -1 if n % 2 else 1
    sinH, cosH = [Box(0)], [Box(sign)]
    u = []
    for m in range(1, order+2):
        w = [comb(m-1, j)*[A,-B,-A,B][j%4] for j in range(m)]
        sinH.append(sum((z*t for z, t in zip(w, reversed(cosH))), Box(0)))
        cosH.append(-sum((z*t for z, t in zip(w, reversed(sinH[:-1]))), Box(0)))
        # sin(3 delta)*U=(3/kappa)*cos(3 delta)*sin(H). Divide out
        # the simple zero using derivative m in both sides of the identity.
        rhs = sum((sinH[m-j]*(comb(m,j)*3**j*(-1)**(j//2)) for j in range(0, m+1, 2)), Box(0))
        other = sum((u[m-j]*(comb(m,j)*3**j*(-1)**(j//2)) for j in range(3, m+1, 2)), Box(0))
        u.append((three_over_kappa*rhs-other)/(3*m))
    return u, cosH[:-1]


def pole_check():
    max_width = [0, 0]
    tests = 0
    for k, l in WAVES:
        u, v = harmonic(k, l)
        for pole in range(6):
            found = direct_pole(k, l, pole, 16)
            for j, c in enumerate([u, v]):
                rotated = [(m, cmul(a, root6(pole*m))) for m, a in c.items()]
                for r, want in enumerate(found[j]):
                    val = sum((z[r%2]*(m**r*(-1)**((r+1)//2)) for m,z in rotated), Box(0))
                    # For n>=101 the ratios of n^p 5^n/n! are <1/2, p<=17.
                    assert 10*102**17 < 102*101**17
                    tail = ceildiv((8 if j == 0 else 4)*101**(r+1-j)*5**101*S, factorial(101))
                    got = val.inflate(tail)
                    assert got.covers(want), (k, l, pole, j, r)
                    max_width[j] = max(max_width[j], got.b-got.a)
                    tests += 1
    assert max(max_width)*10**25 < S
    print(f"Passed {tests} pole derivative comparisons (orders 0 to 16), maximum widths {[x/S for x in max_width]}", flush=True)


def tail_factor():
    # Bound the full scalar tail using rational arithmetic.
    t = lambda n: Fraction(5**n*(1+n)**16, factorial(n))
    b = 2*sum(t(j) for j in range(101))
    u = 4*sum(j*t(j) for j in range(101))
    bt, ut = 4*t(101), 8*101*t(101)
    ratio = Fraction(5,101)*Fraction(102,101)**17
    assert 0 < ratio < Fraction(1,2)
    return 2*((b+bt)*(u+ut)-b*u)


def real_coeff(co, si):
    return [(Box(a)/10**10, Box(-b)/10**10) for a,b in zip(co,si)]


def direct_p(c):
    a, b, d = c[:3]
    return {0:cadd(a, times(b, -1)), 6:times(cadd(b, (d[1], -d[0])), Box(1)/2),
            -6:times(cadd(b, (-d[1], d[0])), Box(1)/2)}


def direct_radial(c):
    # Build orientation coefficients from x=(z+z^-1)/2,
    # y=(z-z^-1)/(2i), m=(z^2+z^-2)/2 by Laurent multiplication.
    first = {}
    second = {}
    half = Box(1)/2
    for n in (-1,1):
        y = (Box(0), -n*half)
        for table,j in [(first,3),(second,7)]:
            table[n] = cadd(table.get(n, ZERO), times(c[j],half), cmul(c[j+1],y))
        m = times(cadd(times(c[5],half), cmul(c[6],y)),half)
        for mshift in (-2, 2):
            first[n+mshift] = cadd(first.get(n+mshift,ZERO), m)
    for m in first:
        yield abs(m), first[m], second.get(m, ZERO)


def radial_groups(contributions):
    out = defaultdict(int)
    # W1(2s)=2(T1+T3+T5); W2(2s)=2T1+2T3+(2/3)T5+(4/3)T7.
    for f,a,b in contributions:
        for d,r1,r2 in [(1,2,6),(3,2,6),(5,2,2),(7,0,4)]:
            v = cadd(times(a,r1), times(b,Box(r2)/3))
            out[f, d] += norm(v)
    return out


def fourier_check():
    tail = tail_factor()
    passed = 0
    out = {}
    for a, data in DATA.items():
        assert data["scale"] == 10**10
        grouped = defaultdict(lambda: defaultdict(int))
        radial = defaultdict(list)
        tail_group = defaultdict(int)
        for k,l,co,si in data['waves']:
            g = k*k+k*l+l*l
            c = real_coeff(co,si)
            u,v = harmonic(k,l)
            P = direct_p(c)
            amps = defaultdict(int)
            freq = {}
            for m in range(-105, 106, 2):
                z = cadd(*(cmul(p,u.get(m-r,ZERO)) for r,p in P.items()))
                freq[m] = 2*norm(z)
            # Sum all signed modes, without sign pairing.
            for n,z in v.items():
                vmag = norm(z)
                for m,umag in freq.items():
                    amps[abs(m+n),abs(m-n)] += ceildiv(umag*vmag,S)
            for key, val in amps.items():
                grouped[g][key] += val
                passed += 1
            w = sum(norm(p)*(1+abs(r))**16 for r,p in P.items())
            tau = ceildiv(w*tail.numerator,tail.denominator)
            tail_group[g] += tau
            radial[g].extend(direct_radial(c))
        for j,(x,y) in enumerate(data["spin"],-2):
            radial[0].append((abs(1+6*j), (Box(x)/10**10,Box(0)), (Box(y)/10**10,Box(0))))
        for g, terms in radial.items():
            for key,h in radial_groups(terms).items():
                grouped[g][key] += h
        sampled=ref.waves(data)
        assert set(grouped) == set(sampled) == {0,1,3,4,7}
        out[a] = {}
        for g,row in sampled.items():
            # Compare every absolute group after weighting by a common upper
            # bound on the powers needed in all pure eighth derivatives.
            mismatch = sum(abs(row.get((f,d),0)*(S//D)-grouped[g].get((f,d),0))*
                           (1+max(f,d))**16 for f,d in set(row)|set(grouped[g]))
            assert mismatch+tail_group[g] < S//10**8, (a,g,mismatch/S)
            check = defaultdict(lambda:[0]*9)
            for (f,d),amp in grouped[g].items():
                for r in range(9):
                    check[d][r] += f**r*amp
            out[a][g] = (dict(check),tail_group[g])
    print(f"Passed {passed} groups of Fourier modes, including a weighted comparison of Bessel and sampled amplitudes", flush=True)
    return out


def grid_check():
    # Convert the explicit monomial formula to translated powers by binomial
    # expansion, independent of the recurrence used by the published checker.
    Y = 2*160**2
    grid = {}
    for n in range(1,100,2):
        c = {}
        for j in range((n+1)//2):
            k = n-2*j
            num = (-1)**j*n*comb(n-j,j)*2**(k-1)
            assert num % (n-j) == 0
            c[k] = (num//(n-j))*Y**(n-k)
        tr = [[(k-m, v*comb(k,m)) for k,v in c.items() if k>=m] for m in range(n+1)]
        bn = [[comb(m,r) if m>=r else 0 for m in range(n+1)] for r in range(9)]
        rows = [[0]*9]
        for j in range(1,161):
            X = Y-(161-j)**2-(160-j)**2
            Z = 321-2*j
            xx = [X**k for k in range(n+1)]
            translated = [abs(sum(v*xx[k] for k,v in row))*Z**m for m,row in enumerate(tr)]
            cur = [S]
            for r in range(1,9):
                num = sum(x*y for x,y in zip(translated,bn[r]))
                v = 0 if r>n else ceildiv(S*num,Y**(n-r)*Z**r)
                cur.append(max(v,rows[-1][r]))
            rows.append(cur)
        grid[n] = rows
    for n, rows in grid.items():
        assert [[ceildiv(x,S//D) for x in row] for row in rows] == ref.cheb_grid()[n]
    return grid


def cheb_check():
    grid = grid_check()
    result = {}
    H = 160**2
    for n in range(1,206,2):
        markov = [S]
        prod = 1
        for r in range(1,9):
            prod *= (n*n-(r-1)**2)*2
            markov.append(ceildiv(S*prod,factorial(2*r)))
        for j in range(1,161):
            p = H-(160-j)**2
            gap = H*H-p*p
            vals = markov.copy()
            if gap:
                a = (n*H*S)**2
                first = highroot(ceildiv(a,gap))
                vals[1] = min(vals[1], first)
                for r in range(2,min(8,n)+1):
                    num = H*((2*r-3)*p*(r-1)*vals[r-1] + (n*n-(r-2)**2)*H*vals[r-2])
                    vals[r] = min(vals[r],ceildiv(num,gap*r*(r-1)))
            if n in grid:
                vals = [min(x,y) for x,y in zip(vals, grid[n][j])]
            result[n,j] = vals
    print(f"Matched all {len(grid)*160*9} Chebyshev bounds up to degree 99, prepared {len(result)*9} supplementary bounds", flush=True)
    return result


if __name__ == "__main__":
    pole_check()
    fourier_check()
    cheb_check()
