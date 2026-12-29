"""Second implementation of Section 13. Use rational lower and upper
bounds on b throughout, and generate possible offsets around each target.
The other implementation works in Q(sqrt(3)) and scans a rectangle.
"""
import json
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

S, M, n = 10**8, 30000, 10**30
L = isqrt(3*n*n//4)
H = L+1
assert 4*L*L < 3*n*n < 4*H*H and L*6 > 5*n
rows = json.loads(Path(__file__).with_name('free-edits.json').read_text())


def offsets(targets):
    candidates = set()
    for x, y in targets:
        # |u - 2x/S| < 2, |w - y/(bS)| < 1/b < 1.2.
        # Use both bounding floors, including for negative coordinates.
        low, high = sorted(y*n//(S*k) for k in (L,H))
        for w in range(low-1,high+3):
            for u in range(2*x//S-1,2*x//S+3):
                if (w-u) % 2:
                    continue
                # 4 n S^2 times (distance^2 - 1), using b^2 = 3/4.
                value = n*((2*x-u*S)**2+4*y*y+(3*w*w-4)*S*S)
                vals = [value-8*w*S*y*k for k in (L,H)]
                assert max(vals)<0 or min(vals)>=0
                if max(vals)<0:
                    candidates.add((u,w))
    return candidates


def span(v, a, t):
    # Range containing 2*n*M*S times h(v) for both endpoint slopes.
    u, w = v
    heights = [S*(r*u*n - 2*M*w*k) for r in (a,t) for k in (L,H)]
    return min(heights), max(heights)


def audit(a, t, W, j, P):
    assert all(type(z) is int for z in (a,t,W,j))
    assert all(type(x) is int and type(y) is int for x,y in P)
    assert t>a>=0 and W>0 and j>=0 and P
    diffs = {(x-u,y-v) for x,y in P for u,v in P}
    assert len(P)==len(set(map(tuple,P)))
    assert max(x*x+y*y for x,y in P)<(9*S)**2
    assert max(x*x+y*y for x,y in diffs)<(11*S)**2
    assert 1000*W < 68*M*S
    assert min((x*x+y*y for x,y in diffs if x or y),default=S*S)>=S*S
    # An old point can qualify only if at least one new point p has
    # h(v)-h(p)>-delta at one of the two endpoints.
    harmful = set()
    for v in offsets(P):
        for r in (a,t):
            top = span(v,r,r)[1]
            if any(top > 2*n*(r*x-M*y-W) for x,y in P):
                harmful.add(v)
    assert len(harmful) < len(P)
    # Test both signs of every competing step.
    steps = set()
    for v in offsets(diffs)-{(0,0)}:
        lo,hi = span(v,a,t)
        if lo < 2*n*W and hi > -2*n*W:
            steps.add(v)
    assert {(-u,-w) for u,w in steps} == steps
    assert len(steps) <= 2*j
    # Lower bound using an upper rational approximation to the norm.
    norm = isqrt((M*M+t*t)*n*n)+1
    assert 10000*W*n >= 211*(1+j)*S*norm
    return len(P)-len(harmful), len(steps)//2


assert len(rows) == 23
assert rows[0][0]==0 and all(p[1]==q[0] for p,q in zip(rows,rows[1:]))
assert 3*rows[-1][1]**2 >= M*M
stats=[audit(*row) for row in rows]
print("Alternate free-boundary check passed for all 23 closed intervals.")
print("Minimum local gain", min(x for x,j in stats), "and maximum number of competing pairs", max(j for x,j in stats))
