"""Compare the packaged C++ ray evaluator with direct analytic enclosures.
The generated executable runs only in a temporary directory.
"""
from array import array
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from math import factorial
import os
import subprocess
from independent import (PI, SQ3, S, Box, DATA, ROOT, sqrtpos, ceildiv,
                         cmul, conj, root6)
from boxes import sincos

assert __debug__
ONE = 2**55
CPP = r"""
#include "faces.hpp"
#include <memory>
void output(R x){
  I v[2]={x.l,x.h};
  std::cout.write(reinterpret_cast<char *>(v),sizeof(v));
}
int main(){
  Calibration d[2]={Calibration(0),Calibration(1)};
  int id;
  I a,b,c,e,u,v;
  while(std::cin >> id >> a >> b >> c >> e >> u >> v){
    C ray={{a,b},{c,e}};
    R t={u,v};
    U r(d[id],ray);
    for(int j=0;j<nw;++j){
      output(r.part(d[id].f[j],j));
      output(r.phase[j].c);
      output(r.phase[j].s);
    }
    Face edge;
    edge.edge(d[id],ray,2,0,0,true);
    for(auto w:edge.v) output(w);
    // Verify the two zero expressions even though interpolation normally
    // short circuits the corresponding nodes.
    for(int k=0;k<2;++k){
      Face z;
      z.init(d[id],k==0 ? pi/6 : pi/3,k==0 ? R(0) : rat(3,8),
             k==0 ? R(0) : rat(5,7),t,k==0);
      for(auto w:z.v) require(w.l<=0 && w.h>=0);
    }
  }
  return !std::cin.eof();
}
"""


def dyadic(x):
    return (x.a*ONE//S, ceildiv(x.b*ONE,S))


def direct_sc(t):
    # Direct Taylor evaluation. Deliberately use the full phase t instead
    # of reducing by an integral multiple of pi as in the C++ ray formula.
    assert t.absmax() < 10*S
    assert 10**224*S < factorial(224)
    assert 10**225*S < factorial(225)
    s = v = t
    c = u = Box(1)
    z = -t*t
    for j in range(1,112):
        v = v*z/((2*j+1)*2*j)
        u = u*z/((2*j-1)*2*j)
        s += v
        c += u
    return s.inflate(1), c.inflate(1)


def cases():
    small = [Q(1,2**r) for r in (16,32,45,53,58,64,100)]
    broad = [Q(1,r) for r in (6,8,12,18,24,48,96,512)]
    tie = Q(1,6)-Q(1,2**64)
    offsets = [Q(0)] + [q*sign for q in small+broad+[tie] for sign in (1,-1)]
    for id in (0,1):
        base = (SQ3/2,Box(1)/2) if id else (Box(1),Box(0))
        for pole in range(6):
            for q in offsets:
                s,c = sincos(abs(q))
                if q < 0:
                    s = -s
                w = cmul(cmul(base,root6(pole)),(c,s))
                t = PI*Box((Q(id,6)+Q(pole,3)+q).numerator)/(Q(id,6)+Q(pole,3)+q).denominator
                yield (id,*dyadic(w[0]),*dyadic(w[1]),*dyadic(t)),(id,pole,q,w,c,s)


def direct(id,pole,q,w,c,s):
    data = DATA[str(id)]
    a,b = [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)][pole]
    s3,c3 = sincos(3*abs(q))
    s6,c6 = direct_sc(PI*Box(q.numerator*6)/q.denominator)
    waves, edges = [], []
    for k,l,co,si in data['waves']:
        K = 2*PI*sqrtpos(k*k+k*l+l*l)/SQ3
        n = k*b-l*a
        A = PI*(2*k*a+k*b+l*a+2*l*b)/SQ3
        B = PI*n
        phase = B*c+A*s
        sine,cosine = direct_sc(phase)
        if q:
            value = (1 if q>0 else -1)*3*c3*sine/(K*s3)
        else:
            value = (-1 if n%2 else 1)*A/K
        waves += [value,cosine,sine]
        # Midpoint phase at a length-two diametral edge is exactly zero.
        x = (A*c-B*s)/K
        y = phase/K
        m = x*x-y*y
        p = 2*value*cosine
        X,Y = 6*x,6*y
        parts = [p,p*(c6-1),p*s6,X,Y,m*X,m*Y,X,Y]
        for row in co,si:
            edges.append(sum((u*v for u,v in zip(parts,row)),Box(0))/10**10)
    spin = Box(0)
    for j,(g,h) in enumerate(data['spin'],-2):
        f = 6*j+1
        z = (Box(1),Box(0))
        for _ in range(abs(f)):
            z = cmul(z,w if f>0 else conj(w))
        spin += z[0]*(6*(g+h))
    return waves+edges+[spin/10**10]


def compare():
    samples = list(cases())
    inp = ''.join(' '.join(map(str,row))+'\n' for row,_ in samples)
    with TemporaryDirectory() as tmp:
        binary = str(Path(tmp)/'rays')
        subprocess.run([os.environ.get('CXX','g++'),'-O2','-std=c++20','-I',str(ROOT),'-x','c++','-','-o',binary],
                       input=CPP.encode(),check=True)
        buf = subprocess.run([binary],input=inp.encode(),stdout=subprocess.PIPE,check=True).stdout
    raw = array('q')
    raw.frombytes(buf)
    assert raw.itemsize == 8 and len(raw) == 2*76*len(samples)
    values = iter(raw)
    width = 0
    for _,sample in samples:
        for j,x in enumerate(direct(*sample)):
            lo,hi = next(values),next(values)
            assert lo*S <= ONE*x.a and hi*S >= ONE*x.b,(sample[:3],j,lo,hi,dyadic(x))
            if j<45 and j%3 == 0:
                width = max(width,hi-lo)
    print(f"Passed {len(samples)} rays at and near poles, including angular offsets of pi/2^100")
    print(f"Passed {45*len(samples)} C++ ray and wave phase enclosures")
    print(f"Passed {31*len(samples)} C++ coefficients of length-two edges")
    print(f"Passed {62*len(samples)} forced-zero face coefficient tests before zero shortcuts")
    print(f"Widest resulting C++ ray interval {width/ONE}")


if __name__ == '__main__':
    compare()
