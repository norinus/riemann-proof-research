"""Finite exact regression tests for the fixed-degree primorial obstruction.
Requires sympy. Tests are not an asymptotic proof or a proof of RH.
"""
from fractions import Fraction as F
from math import prod
import unittest
import sympy as sp


def divisor_mu(primes):
    ds = {1: 1}
    for p in primes:
        ds.update({p*d: -v for d, v in list(ds.items())})
    return ds


def poly(a, x):
    return sum((v*x**j for j, v in enumerate(a)), F(0))


def example(primes, a, high):
    ds = divisor_mu(primes)
    q = prod(primes)
    c = {d: -mu*poly(a, F(d,q)) for d, mu in ds.items() if d > 1}
    b = sum((v/k for k,v in high.items()), F(0))
    assert all(k >= q for k in high)
    r = [1-sum((v*F(n%d,d) for d,v in c.items()), F(0))-b*n for n in range(q)]
    return q, c, b, r


def exact_projection(r, order):
    """Normalized cyclic difference evaluated at a primitive root of given order."""
    q = len(r)
    assert q % order == 0 and order > 1
    folded = [F(0)]*order
    for n in range(q):
        folded[n%order] += (r[n]-r[n-1])/q
    x = sp.Symbol('x')
    return sp.Poly(sum(v*x**j for j,v in enumerate(folded)), x, domain=sp.QQ).rem(
        sp.Poly(sp.cyclotomic_poly(order,x), x, domain=sp.QQ))


class Checks(unittest.TestCase):
    def test_exact_fourier_projection(self):
        for ps in ((2,3,5),(2,3,5,7)):
            q,c,b,r = example(ps,[F(2,3),F(-5,7),F(9,4)],{prod(ps)+1:F(-4,3)})
            x = sp.Symbol('x')
            base = exact_projection(r,q)
            self.assertEqual(base,sp.Poly(c[q]/q+b,x,domain=sp.QQ))
            for p in ps:
                self.assertEqual(exact_projection(r,q//p)-base,sp.Poly(c[q//p]/(q//p),x,domain=sp.QQ))

    def test_coefficient_bound(self):
        for ps in ((2,3,5),(2,3,5,7)):
            q,c,b,r = example(ps,[F(-3),F(100),F(-80)],{prod(ps):F(9,2)})
            e = sum((r[n]**2/F(n*(n+1)) for n in range(1,q)),F(0))
            for p in ps:
                self.assertLessEqual(c[q//p]**2,100*(q*e+F(1,q)))

    def test_perturbation_bounds(self):
        ps = (2,3,5,7)
        q,c,b,r = example(ps,[F(2),F(-5,3),F(7,4)],{210:F(11,3)})
        _,_,_,base = example(ps,[F(2)],{210:F(11,3)})
        mass = F(5,3)+F(7,4)
        for n in range(q):
            eta = abs(r[n]-base[n])
            self.assertLessEqual(eta,mass*2**len(ps))
            self.assertLessEqual(eta,n*mass*2**len(ps)/q)

    def test_fixed_interpolation(self):
        x = sp.Symbol('x')
        a = [F(-2),F(5,3),F(7,8),F(-9,11)]
        points = [(F(1,p),poly(a,F(1,p))) for p in (2,3,5,7)]
        got = sp.Poly(sp.interpolate(points,x),x,domain=sp.QQ)
        self.assertEqual(got,sp.Poly(sum(v*x**j for j,v in enumerate(a)),x,domain=sp.QQ))


if __name__ == '__main__':
    unittest.main(verbosity=2)
