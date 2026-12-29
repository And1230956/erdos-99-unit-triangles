"""Worked boundary example, wall constants and disk comparison.
All comparisons use rational arithmetic.
"""
from fractions import Fraction as Q
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

root = Path(__file__).resolve().parent.parent
S = 10**8
blo, bhi = Q(86602540,S), Q(86602541,S)
assert blo**2 < Q(3,4) < bhi**2


def example():
    a,t,W,j,ps = json.loads((root/'free-edits.json').read_bytes())[-1]
    assert [a,t,W,j] == [16836,17321,146186126132,1]
    assert ps == [[32000000,12000000],[121000000,62000000]]
    p,q = [(Q(x,S),Q(y,S)) for x,y in ps]
    diff = tuple(x-y for x,y in zip(q,p))
    assert sum(z*z for z in diff) == Q('1.0421')
    delta = Q(W,S*30000)
    assert Q('.04872') < delta < Q('.04873')
    h = lambda r,x,y: Q(r,30000)*x-y
    assert [h(17319,*z) for z in (p,q)] == [Q('.064736'), Q('.078533')]
    e = min(h(17319,*z) for z in (p,q))
    assert e-delta < Q('.04') < e
    near = []
    for i,(x,y) in enumerate((p,q,diff)):
        assert x+1>1 and Q(5,2)-x>1 and 2*blo-abs(y)>1
        excluded = {}
        close = set()
        for u in range(-1,5):
            for w in range(-1,2):
                if (u-w) % 2:
                    continue
                val = (x-Q(u,2))**2 + y*y + Q(3,4)*w*w
                lo,hi = sorted(val-2*y*b*w for b in (blo,bhi))
                if hi<1:
                    close.add((u,w))
                else:
                    assert lo>1
                    excluded[u,w] = lo,hi
        if i<2:
            closest = [(1,-1),(4,0)][i]
            assert excluded[closest][0] > [Q('1.004'),Q('1.008')][i]
            assert all(excluded[closest][1]<v[0] for k,v in excluded.items() if k!=closest)
        near.append(close)
    assert near[0] | near[1] == {(0,0),(1,1),(2,0),(3,1)}
    assert near[2] == {(1,1),(2,0),(3,1)}
    assert min(h(r,*z) for r in (a,t) for z in (p,q)) == Q('.059052')
    for u,w in near[0] | near[1]:
        proj = [h(r,Q(u,2),w*b) for r in (a,t) for b in (blo,bhi)]
        if (u,w)==(2,0):
            assert min(proj)>Q('.5')
        else:
            assert max(proj)<Q('.000025')<Q('.059052')-delta
        if (u,w) in near[2]:
            if (u,w)==(3,1):
                assert max(map(abs,proj))<delta
            else:
                assert min(proj)>delta or max(proj)<-delta
    assert W**2-4220000**2*(30000**2+t**2)==536613281424
    print("Section 13. All assertions in the last interval and the two-for-one example passed.")


def disk():
    l,g,G = Q('.2148'),Q('.2063'),Q('.2067')
    piup = Q(355,113)
    pilo = Q(31415,10000)
    tick = 113187804032455044
    assert pilo < Q(tick,2**55) < Q(tick+1,2**55) < piup
    # cos(pi/12)^2 = (1+b)/2
    assert Q('.21617481')**2*(1+blo)/2 > (G*Q('1.01'))**2
    assert Q('.21701705') > l*Q('1.01')
    assert bhi/2-Q('.0211') < Q('.412')
    assert bhi*Q('.412')<2*G
    # Section 15. The inner average and the two outer slopes.
    d,H = Q('.0552'), Q('.142')
    assert (1-blo)*Q('.412') < d and H+d+l == Q('.412')
    assert G-g==Q(1,2500)
    phi=Q(0)
    assert piup < Q(22,7)
    a=Q(22,7)
    assert (2*d)**2+(a*d)**2 < g**2
    for left,slope in [(Q(1,2),Q(19,8)),(Q(3,4),Q(13,8))]:
        right=left+Q(1,4)
        assert d+H*(phi-left*slope) < 0 # u is increasing
        phi += (right-left)*slope
        assert ((d+H*phi)/right)**2+(a*H*slope/12)**2 < g**2
        assert phi == (Q(19,32) if right < 1 else 1)
    assert (6*bhi-4)/4 < Q('.300') < 2*G
    c = bhi/2-Q(1,4)
    assert l>c and (l-c)**2>Q('.00101')
    print("The wall and disk thresholds passed. The interface constants differ by 1/2500.")
    print("Section 19. The final strict gain exceeds 0.00101.")


if __name__ == '__main__':
    example()
    disk()
