"""Integer certificate for the 23 straight-boundary exchanges in Section 13.
Run python3 free-check.py with assertions enabled. All lengths in the data
use scale S, the slope endpoints use M, and W is in units of 1/(M*S).
"""
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions to run the verifier")

S = 10**8
M = 30000
rows = json.loads(Path(__file__).with_name("free-edits.json").read_bytes())


def positive(x, y):
    """Test x + y sqrt(3) > 0 for integers."""
    if y > 0:
        return x >= 0 or 3*y*y > x*x
    return x > 0 and x*x > 3*y*y


def check(a, t, W, j, points):
    assert all(type(k) is int for k in [a, t, W, j])
    assert 0 <= a < t and W > 0 and j >= 0 and points
    for i, (x, y) in enumerate(points):
        assert type(x) is int and type(y) is int
        assert all((x-X)**2+(y-Y)**2 >= S*S for X, Y in points[:i])
    # A point or difference has coordinate magnitudes at most 2*mx, 2*my.
    # For distance below S we therefore need |u| < 4*mx/S+2 and
    # |w| < 4*my/S+2, since the lattice row step exceeds S/2.
    U, V = [2+4*max(map(abs, coords))//S for coords in zip(*points)]
    e = [min(tau*x-M*y for x, y in points) for tau in (a, t)]
    old = rivals = 0
    diffs = [(x-X, y-Y) for x, y in points for X, Y in points]
    for u in range(-U, U+1):
        for w in range(-V, V+1):
            if (u-w) % 2:
                continue
            p, q = u*S//2, w*S//2  # lattice offset (p, q sqrt(3))
            def near(zs):
                return any(positive(S*S-(x-p)**2-y*y-3*q*q, 2*y*q) for x, y in zs)
            lo, hi = min(a*p, t*p), max(a*p, t*p)
            if any(positive(tau*p-z+W, -M*q) for tau, z in zip((a,t),e)):
                old += near(points)
            if (u, w) > (0, 0) and positive(W-lo, M*q) and positive(W+hi, -M*q):
                rivals += near(diffs)
    assert old < len(points) and rivals <= j
    assert W**2 >= (2110000*(j+1))**2 * (M*M+t*t)
    return old, rivals


end = total = 0
for a, t, W, j, points in rows:
    assert a == end
    check(a, t, W, j, points)
    end = t
    total += len(points)
assert len(rows) == 23 and total == 239
assert end == 17321 and 3*end*end >= M*M
print(f"Free boundary passed. {len(rows)} intervals, {total} points, gain at least 0.0211.")

