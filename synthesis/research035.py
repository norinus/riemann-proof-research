"""Exact finite checks for quadratic-log boundary obstruction; not an RH proof."""
from fractions import Fraction as F
from itertools import product
from math import prod
import unittest


def prime_list(n):
    return [p for p in range(2, n+1) if all(p % d for d in range(2, p) )]


def arithmetic(n):
    # Formal additive weights, not numerical logarithms.
    ps = prime_list(n)
    mu, w, lam = [0]*(n+1), [0]*(n+1), [0]*(n+1)
    for k in range(1, n+1):
        x, sign = k, 1
        for p in ps:
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            if e:
                w[k] += e*p
                sign *= -1 if e == 1 else 0
                if p**e == k:
                    lam[k] = p
        mu[k] = sign
    return ps, mu, w, lam


def det3(m):
    a,b,c = m
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
            -a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def family_scope(candidate):
    return all(candidate.get(k) == v for k,v in {
        'basis':'primorial_divisors', 'variable':'log(d)/log(Q)',
        'multiplier':'-mu', 'corrections':'finite_k_ge_Q',
        'degree_policy':'eventual_at_most_two'}.items())


class Checks(unittest.TestCase):
    def test_convolution_and_hyperbola(self):
        N = 100
        _,mu,w,lam = arithmetic(N)
        for n in range(1,N+1):
            lhs = sum(mu[d]*w[d]**2 for d in range(1,n+1) if n%d == 0)
            rhs = sum(lam[d]*lam[n//d] for d in range(1,n+1) if n%d == 0)-lam[n]*w[n]
            self.assertEqual(lhs,rhs)
            h = int(n**0.5)
            direct = sum(lam[i]*lam[j] for i in range(1,n+1) for j in range(1,n//i+1))
            self.assertEqual(direct,2*sum(lam[i]*sum(lam[1:n//i+1]) for i in range(1,h+1))-sum(lam[1:h+1])**2)

    def test_exact_boundary(self):
        for y in (3,5,7,11,13):
            ps,mu,w,lam = arithmetic(2*y)
            Q = prod(p for p in ps if p<=y)
            rows = [(1,1,0)]
            for p in ps:
                if p<=y:
                    rows += [(d*p,-m,v+p) for d,m,v in rows]
            for a,b,c,h in ((1,2,3,F(1,7)),(-2,1,-1,F(-2,9)),(3,0,0,F(0))):
                P = lambda z:a+b*z+c*z*z
                t = sum(F(m*P(v),d) for d,m,v in rows)-h
                for n in range(1,min(Q,2*y)):
                    T = sum(mu[d]*w[d]**2*(n//d) for d in range(1,n+1))
                    B = sum(P(p) for p in ps if y<p<=n)
                    r = 1+sum(m*P(v)*F(n%d,d) for d,m,v in rows)-h*n
                    self.assertEqual(r,1-a+t*n+b*sum(lam[1:n+1])-c*T-B)

    def test_moment_determinant(self):
        # Positive rational measures on three ordered, disjoint supports.
        blocks = [[(F(j,10),F(j+1,7)) for j in js] for js in ((1,2),(3,4),(5,6))]
        M = [[sum(weight*x**k for x,weight in block) for k in range(3)] for block in blocks]
        D = sum(w1*w2*w3*(x2-x1)*(x3-x1)*(x3-x2)
                for (x1,w1),(x2,w2),(x3,w3) in product(*blocks))
        self.assertEqual(det3(M),D)
        self.assertGreater(D,0)
        cumulative = [[sum(M[i][j] for i in range(k+1)) for j in range(3)] for k in range(3)]
        self.assertEqual(det3(cumulative),D)

    def test_scope(self):
        base = dict(basis='primorial_divisors', variable='log(d)/log(Q)', multiplier='-mu',
                    corrections='finite_k_ge_Q', degree_policy='eventual_at_most_two')
        self.assertTrue(family_scope(base))
        for k,v in (('degree_policy','fixed_three'),('degree_policy','finite_sample'),
                    ('corrections','arbitrary'),('variable','d/Q')):
            self.assertFalse(family_scope(dict(base,**{k:v})))


if __name__ == '__main__':
    unittest.main(verbosity=2)
