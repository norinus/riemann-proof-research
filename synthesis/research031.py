"""Exact primorial-family obstruction certificates; not a proof of RH."""
from fractions import Fraction as F
from math import gcd, prod
import unittest


def primes(y):
    return [p for p in range(2, y+1) if all(p%d for d in range(2, p) if d*d <= p)]


def parameters(y):
    ps = primes(y)
    return prod(ps), prod(p-1 for p in ps)


def prefix_moments(y):
    s = F(y, y+1)
    h = sum((F(1, n+1) for n in range(1, y+1)), F(0))
    v = y-h-h*h/s
    return s, h, v


def coeffs(y, a, corrections):
    q, _ = parameters(y)
    assert all(k >= q for k in corrections)
    c = {1:F(-a)}
    for p in primes(y):
        c.update({p*d:-v for d,v in list(c.items())})
    del c[1]
    for k,v in corrections.items():
        c[k] = c.get(k, F(0))+v
    return c


def residual(c, n):
    return 1-sum((v*F(n%k,k) for k,v in c.items()), F(0))


def energy(rs):
    return sum((v*v/F(n*(n+1)) for n,v in rs), F(0))


def corrected_lower(y):
    q, phi = parameters(y)
    assert y >= 3
    return F((phi//2-1)**2, q)


class Checks(unittest.TestCase):
    def test_divisor_formula(self):
        for y in (3,5,7):
            q, phi = parameters(y)
            a = F(3,7)
            corrections = {q:F(2,3),q+1:F(-5,9)}
            c = coeffs(y,a,corrections)
            t = a*F(phi,q)-sum(v/k for k,v in corrections.items())
            count = 0
            for n in range(1,q):
                count += gcd(n,q)==1
                self.assertEqual(residual(c,n),1-a*count+t*n)
                if n <= y:
                    self.assertEqual(count,1)

    def test_prefix_square(self):
        for y in (3,5,7,11,31):
            s,h,v = prefix_moments(y)
            self.assertGreater(v,0)
            for u,t in ((F(1,3),F(-2,7)),(F(-5,8),F(1,9)),(F(0),F(0))):
                e = energy((n,u+t*n) for n in range(1,y+1))
                self.assertEqual(e,s*(u+t*h/s)**2+v*t*t)

    def test_two_block_certificate(self):
        for y in (3,5,7,11):
            q,phi = parameters(y)
            _,_,v = prefix_moments(y)
            for a,t in ((F(1),F(0)),(F(2,3),F(-1,8)),(F(0),F(1,12))):
                count = 0
                rs = []
                for n in range(1,q):
                    count += gcd(n,q)==1
                    rs.append((n,1-a*count+t*n))
                e = energy(rs)
                self.assertGreaterEqual(e,v*t*t)
                self.assertLessEqual(a*a*phi*phi,12*(q*e+1+q*q*e/v))

    def test_elementary_density_bound(self):
        for y in range(3,101):
            q,phi = parameters(y)
            j = (y+5)//6
            self.assertGreaterEqual(F(phi,q)**12*j**5,F(1,3**17))

    def test_exact_prefix_failure(self):
        for y in (3,5,7,11):
            q,phi = parameters(y)
            c = coeffs(y,F(1),{q:F(phi)})
            self.assertTrue(all(residual(c,n)==0 for n in range(1,y+1)))
            self.assertGreaterEqual(energy((n,residual(c,n)) for n in range(q//2,q)),corrected_lower(y))


if __name__ == '__main__':
    unittest.main(verbosity=2)
