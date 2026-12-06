"""Finite exact checks for the affine-log obstruction, not an RH proof."""
from fractions import Fraction as F
from math import prod
import unittest


def primes(n):
    return [p for p in range(2, n+1) if all(p%d for d in range(2, int(p**0.5)+1))]


def divisors(ps, weights):
    rows = [(1, 1, 0)]
    for p in ps:
        rows += [(d*p, -mu, w+weights[p]) for d, mu, w in rows]
    return rows


def psi(n, weights):
    out = 0
    for p in primes(n):
        q = p
        while q <= n:
            out += weights[p]
            q *= p
    return out


def check_blocks(y, a, b, correction):
    # Additive integer weights stand for formal prime logarithms.
    weights = {p: p*p-3*p+7 for p in primes(2*y)}
    ps = primes(y)
    q = prod(ps)
    rows = divisors(ps, weights)
    s = sum(F(mu*(a+b*w), d) for d,mu,w in rows)
    delta = prod(F(p-1,p) for p in ps)
    h = sum(F(weights[p],p-1) for p in ps)
    assert s == delta*(a-b*h)
    t = s-correction
    for n in range(1,min(2*y,q)):
        r = 1+sum(mu*(a+b*w)*F(n%d,d) for d,mu,w in rows)-correction*n
        boundary = sum(a+b*weights[p] for p in primes(n) if p>y)
        assert r == 1-a+t*n+b*psi(n,weights)-boundary
    for n in range(q//2,q):
        r = 1+sum(mu*(a+b*w)*F(n%d,d) for d,mu,w in rows)-correction*n
        assert abs(r-1-(t-s)*n) <= sum(abs(a+b*w) for d,mu,w in rows)


def rejected_family(candidate):
    """Only a declared eventual affine-log schedule; never finite samples."""
    return (candidate.get('basis') == 'primorial_divisors'
            and candidate.get('variable') == 'log(d)/log(Q)'
            and candidate.get('multiplier') == '-mu'
            and candidate.get('corrections') == 'finite_k_ge_Q'
            and candidate.get('degree_policy') == 'eventual_at_most_one')


class Checks(unittest.TestCase):
    def test_blocks(self):
        for y in (3,5,7,11):
            for a,b,correction in ((1,0,F(0)),(-2,3,F(7,11)),(4,-1,F(-2,3))):
                check_blocks(y,a,b,correction)

    def test_scope(self):
        base = dict(basis='primorial_divisors', variable='log(d)/log(Q)',
                    multiplier='-mu', corrections='finite_k_ge_Q',
                    degree_policy='eventual_at_most_one')
        self.assertTrue(rejected_family(base))
        for key, value in (('degree_policy','finite_sample'), ('degree_policy','fixed_two'),
                           ('corrections','arbitrary'), ('variable','d/Q')):
            self.assertFalse(rejected_family(dict(base, **{key:value})))

    def test_boundary_nonzero_factor(self):
        # Algebraic relation only: C=e^-gamma lies strictly between 1/2 and 1.
        for c in (F(51,100), F(3,5), F(99,100)):
            a = F(3,7)
            b = -c*a/(1-c)
            self.assertEqual(a+b, a*(1-2*c)/(1-c))
            self.assertNotEqual(a+b,0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
