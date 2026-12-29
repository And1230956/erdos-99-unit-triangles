"""Wave indices for the complex products in characters(), and the reflection identity."""
from pathlib import Path
from math import isqrt
from fractions import Fraction as Q
import json
if not __debug__: raise RuntimeError("Enable assertions")
data=json.loads(Path('data.json').read_text())
sigma=(1,1,-1,1,-1,1,-1,1,-1)
for a in (0,1):
    waves=data[str(a)]['waves']
    def add(x,y):return tuple(i+j for i,j in zip(x,y))
    def opp(x):return tuple(-i for i in x)
    x,y=(1,0),(0,1)
    p=add(x,opp(y))
    D,F,G=add(x,y),add(x,p),add(y,opp(p))
    if not a:
        order=[x,y,p,D,F,G,add(x,x),add(y,y),add(p,p),add(x,D),add(x,F),add(y,D),add(p,F),add(y,G),add(p,opp(G))]
    else:
        order=[x,p,y,F,D,opp(G),add(x,x),add(p,p),add(y,y),add(x,F),add(p,F),add(x,D),add(p,opp(G)),add(y,D),opp(add(y,G))]
    assert order==[(k,l) for k,l,*_ in waves]
    d={(k,l):(c,s) for k,l,c,s in waves}
    d.update({(-k,-l):([-u for u in c],s) for k,l,c,s in waves})
    assert len(d)==30 and all(abs(v)<10**10 for k,l,c,s in waves for v in c+s)
    for k,l,c,s in waves:
        w=(k+l,-l) if not a else (k,-k-l)
        assert d[w]==tuple([u*v for u,v in zip(z,sigma)] for z in (c,s))
    # Horizontal component of K is (2k+l)/2 or k*sqrt(3)/2.
    lower=Q(0)
    for k,l,c,s in waves:
        u=2*k+l if not a else k
        t=10**20
        z=isqrt(t*t*(3 if a else 1)//(k*k+k*l+l*l))
        r=u*c[0]
        lower+=Q(r*(z+int(r<0)),t*2*10**10)
    print('Axis',a,'terminal coefficient exceeds',lower)
    assert lower>Q(21701705 if not a else 21617481,10**8)
    assert (lower/Q(1010,1000))*Q(9659,10000)>Q(2067,10000)
    if not a:assert lower/Q(1010,1000)>Q(2148,10000)
assert (4*Q(9659,10000)**2-2)**2 < 3

