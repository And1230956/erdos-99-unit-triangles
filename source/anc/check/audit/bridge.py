"""Independent exact transfer checks from bounds.json to the C++ shape errors.
No source or output in the check directory is modified.
"""
from functools import cache
from fractions import Fraction as Q
from math import comb, lcm
from itertools import product, combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
from array import array
import os
import json
import subprocess
from independent import PI, S, CERT, ROOT, ceildiv

assert __debug__
NODES = [Q(i,20) for i in [0,1,4,8,12,16,19,20]]


def prod_linear(factors):
    # Product of linear factors with endpoint values a,b. In the unnormalized
    # Bernstein basis this is the ordinary polynomial product of (a+b*t).
    c = [Q(1)]
    for a,b in factors:
        c = [a*x+b*y for x,y in zip(c+[0],[0]+c)]
    return [v/comb(len(c)-1,k) for k,v in enumerate(c)]


def lagrange(x,left,right):
    return prod_linear([((left-y)/(x-y),(right-y)/(x-y)) for y in NODES if y != x])


def bernstein(values,left,right,extra=0):
    n = len(values)-1
    out = [Q(0)]*(n+1+extra)
    for i,w in enumerate(values):
        f = ([(left,right)]*i+[(1-left,1-right)]*(n-i)+[(1,1)]*extra)
        c = prod_linear(f)
        out = [x+w*comb(n,i)*y for x,y in zip(out,c)]
    return out


def check_formulae():
    lines = (ROOT/'tables.hpp').read_text().splitlines()
    nodes, den, weight = [json.loads(line.split('=')[1].strip(';').replace('{','[').replace('}',']')) for line in lines[1:4]]
    assert nodes == [20*x for x in NODES]
    mat = [lagrange(x,Q(0),Q(1)) for x in NODES]
    assert [[Q(x,d) for x in row] for row,d in zip(weight,den)] == list(map(list,zip(*mat)))
    for j in range(128):
        left,right = Q(j,128),Q(j+1,128)
        omega = prod_linear([(left-x,right-x) for x in NODES])
        upper = bernstein([0,262]+[52]*6,left,right,1)
        for x,y in zip(omega,upper):
            assert abs(x)*10**6 <= min(52,y)
    records = []
    for j in range(16):
        left,right = Q(j,16),Q(j+1,16)
        basis = [lagrange(x,left,right) for x in NODES]
        upper = bernstein([0,10]+[Q(12,5)]*6,left,right)
        bzero = prod_linear([(1-left,1-right)]*7)
        for row,t,z in zip(zip(*basis),upper,bzero):
            x,y = sum(map(abs,row)), abs(row[0])
            assert x <= Q(21,10)
            assert x-y <= t
            records.append((x,y,z))
    den = lcm(*(x.denominator for row in records for x in row))
    triples = [tuple(int(x*den) for x in row) for row in records]
    cnt = 0
    for (u,v,w),(x,y,z),(a,b,c) in combinations_with_replacement(triples,3):
        assert 2*(u*x*a-v*y*b) <= 21*(den**3-w*z*c)
        cnt += 1
    print(f"Passed independent Bernstein formula checks including {cnt} triple comparisons",flush=True)


CPP = r"""
#include "shape.hpp"
template<size_t N> void emit(const I (&v)[N]){
  std::cout.write(reinterpret_cast<const char *>(v), sizeof(v));
}
int main(){
  int id;
  while(std::cin >> id){
    Cell c;
    for(int j=0;j<4;++j) require(std::cin >> c.i[j] >> c.n[j]);
    I d[4];
    c.limits(id,d);
    Error e(c,d);
    require(!e.overflow);
    emit(d); emit(e.normal); emit(e.part); emit(e.coeff);
  }
  return !std::cin.eof();
}
"""


def cpp_output(inp):
    with TemporaryDirectory() as temp:
        prog = str(Path(temp)/"charges")
        subprocess.run([os.environ.get("CXX","g++"),"-O2","-std=c++20","-I",str(ROOT),"-x","c++","-","-o",prog],
                       input=CPP.encode(),check=True)
        raw = subprocess.run([prog],input=inp,check=True,stdout=subprocess.PIPE).stdout
    data = array("q")
    assert data.itemsize == 8
    data.frombytes(raw)
    return data


@cache
def limits(calib,shape):
    # Positive measure intersection, independently of integer division.
    indices = [[j for j in range(m) if i*m < (j+1)*n and (i+1)*m > j*n]
               for (i,n),m in zip(shape,(16,8,4))]
    cells = [CERT['boxes'][f'{a},{b},{c}'][str(calib)] for a,b,c in product(*indices)]
    return tuple(map(max,zip(*cells)))


@cache
def raw_charges(den,maximum):
    out = []
    for n,d,scale in zip(den,maximum,[Q(PI.b,6*S),Q(1),Q(1),Q(2*PI.b,S)]):
        out.append(d*(2**55)*scale**8/(n**8*10**12))
    return tuple(out)


def up(x):
    return ceildiv(x.numerator,x.denominator)


@cache
def ideal(left,right,charges,order):
    # Work directly with rational widths and analytic bounds for each
    # Bernstein coefficient before the C++ fixed-point arithmetic.
    axis_charges = []
    for pos,axis in enumerate(order):
        if left and axis == 3:
            assert pos == 3
            q = charges[3]*52*Q(21,2)
            axis_charges.append([0]+[up(q)]*7)
        elif right:
            if axis == 0:
                assert pos == 0
                axis_charges.append([up(charges[0]*v) for v in [52]*6+[262,0]])
            else:
                q = charges[axis]*52*Q(21,10)**(pos-1)
                axis_charges.append([up(q*v) for v in [Q(12,5)]*6+[10,0]])
        else:
            q = charges[axis]*Q(21,10)**pos
            vals = [0,262]+[52]*6 if left else [52]*8
            axis_charges.append([up(q*v) for v in vals])
    out = []
    for triple in product(range(8),repeat=3):
        if right:
            v = sum(row[triple[0]] for row in axis_charges)
        elif left:
            indices = (*triple,int(any(triple)))
            v = sum(row[indices[axis]] for axis,row in zip(order,axis_charges))
        else:
            v = sum(row[0] for row in axis_charges)
        out.append(v)
    return out


def check_charges():
    text = (ROOT/"partition.txt").read_text().replace('/',' ')
    data = cpp_output(text.encode())
    lines = text.splitlines()
    assert len(data) == 524*len(lines)
    ticks = iter(data)
    counts = Counter()
    zeros = 0
    for idx,line in enumerate(lines):
        calib,*xs = list(map(int,line.split()))
        shape = tuple(zip(xs[::2],xs[1::2]))
        left = all(i == 0 for i,n in shape[:3])
        right = shape[0][0] == shape[0][1]-1
        assert not (left and right)
        counts[calib,["ordinary","left","right"][left+2*right]] += 1
        d,normal,part = [tuple(next(ticks) for _ in range(4)) for _ in range(3)]
        assert d == limits(calib,shape[:3])
        q = raw_charges(tuple(xs[1::2]),d)
        for k,charge in enumerate(q):
            assert normal[k] >= up(52*charge)
            assert part[k] >= up(262*charge)
        order = sorted(range(4),key=lambda j:(-normal[j],j))
        if left:
            order.remove(3)
            order.append(3)
        if right:
            order.remove(0)
            order.insert(0,0)
        majorant = ideal(left,right,q,tuple(order))
        for j,want in enumerate(majorant):
            have = next(ticks)
            assert have >= want, (idx,j,have,want)
            if (left and j == 0) or (right and j >= 7*64):
                assert have == want == 0
                zeros += 1
    print(f"Passed limits on {len(lines)} interpolation boxes, {len(lines)*512} error coefficients and {zeros} forced zeros")
    print(dict(counts))


if __name__ == "__main__":
    check_formulae()
    check_charges()
