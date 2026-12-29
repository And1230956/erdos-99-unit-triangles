"""Deterministic checks of the certificate and its power-series identities."""
import json
import unittest
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, factorial

import derivative as d


PATH = d.ROOT / "data.json"


def cheb_poly(n):
    # Exact power basis, independent of the certificate's grid recurrence.
    w = [0]*(n+1)
    for j in range(n//2+1):
        k = n-2*j
        v = Q((-1)**j*n*factorial(n-j-1)*2**k, 2*factorial(j)*factorial(k))
        assert v.denominator == 1
        w[k] = v.numerator
    return w


class TestCertificate(unittest.TestCase):
    def test_schema_and_extrema(self):
        cert = json.loads((d.ROOT / "bounds.json").read_text())
        self.assertEqual(cert["data_sha256"], sha256(PATH.read_bytes()).hexdigest())
        self.assertEqual(cert["parts_axy"], [16, 8, 4])
        self.assertEqual(cert["order"], 8)
        self.assertEqual(cert["area_factor_milli"], 1010)
        self.assertEqual(cert["scale"], 10**6)
        boxes = cert["boxes"]
        self.assertEqual(len(boxes), 16*8*4)
        for i, j, k in d.product(range(16), range(8), range(4)):
            box = boxes[f"{i},{j},{k}"]
            self.assertEqual(set(box),{"0","1"})
            for row in box.values():
                self.assertEqual(len(row),4)
                self.assertTrue(all(type(v) is int and 0<v<2**63 for v in row))
        for j in range(4):
            u = max(row[j] for box in boxes.values() for row in box.values())
            self.assertEqual(u, cert["global"][j])

    def test_removable_poles(self):
        # For every input direction, compare the trigonometric interpolant with
        # the exact limiting value at all six poles and with zero halfway.
        data = json.loads(PATH.read_bytes())
        keys = {(k,l) for item in data.values() for k,l,_,_ in item["waves"]}
        tail = 10**10  # 10^-55 after scaling
        for k,l in keys:
            g = k*k+k*l+l*l
            V = d.fourier([d.Z(u) for u in d.rays(k,l)[0]],1)
            a, b = 1, 0
            for _ in range(6):
                pole = d.Z(d.I(2*a+b)/2, b*d.B)
                for ray, zero in [(pole, False), (pole*d.Z(d.B, d.I(1)/2), True)]:
                    v, ray2, acc = ray, ray*ray, d.I(0)
                    for m in range(1, d.N+1, 2):
                        acc += (V[m]*v).x/d.N
                        v = v*ray2
                    sign = (-1)**(abs(k*b-l*a) % 2)
                    direct = d.I(0) if zero else d.I(sign*(2*k*a+k*b+l*a+2*l*b))/2/d.I(g).sqrt()
                    diff = acc-direct
                    self.assertLessEqual(diff.l, tail)
                    self.assertGreaterEqual(diff.h, -tail)
                    self.assertLess(diff.mag(), d.D//10**50)
                a, b = -b, a+b

    def test_chebyshev(self):
        for n in [1,3,5,9,17,31,51,61,63,79,93,99]:
            w = cheb_poly(n)
            for x in [Q(1,2), Q(3,4), Q(15,16), Q(1023,1024), Q(1)]:
                rho = d.rational(x).h
                bound = d.cheb_grid()[n][d.grid_index(rho)]
                for r in range(d.M+1):
                    v = sum((w[k]*comb(k,r)*x**(k-r) for k in range(r,n+1) if w[k]), Q(0))
                    self.assertLessEqual(abs(v)*d.D, bound[r])

    def test_endpoint_cancellations(self):
        for a in [Q(1,6), Q(7,32), Q(1,4), Q(1,3)]:
            R = d.radius(a,a,0)
            u, c = d.trig_series(a, a, d.I(1))
            for p in [1, -2]:
                t=a if p==1 else 1-2*a
                sh,ch=d.trig_series(t,t,d.I(p))
                r,v=d.interval_product(R,sh),d.interval_product(R,ch)
                rr = [d.I(1)/2]+[d.I(0)]*8 if p == 1 else c
                vv = d.interval_product(R,c) if p == 1 else [s-w for s,w in zip(u,R)]
                for x,y in list(zip(r,rr))+list(zip(v,vv)):
                    self.assertLessEqual((x-y).l, 0)
                    self.assertGreaterEqual((x-y).h, 0)
                    self.assertLess((x-y).mag(), d.D//10**50)


if __name__ == "__main__":
    unittest.main()
