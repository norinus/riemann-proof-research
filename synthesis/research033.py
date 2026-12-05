"""Exact finite checks and a scope-aware pre-ranking filter; not an RH proof."""
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
import json
import unittest


def interpolate(primes, values):
    """Coefficients in ascending order, using reciprocal-prime Lagrange nodes."""
    assert len(primes) == len(values) and len(set(primes)) == len(primes)
    out = [F(0)] * len(primes)
    for i, p in enumerate(primes):
        basis = [F(1)]
        for j, q in enumerate(primes):
            if i == j:
                continue
            nxt = [F(0)] * (len(basis) + 1)
            den = F(q, p) - 1
            for k, v in enumerate(basis):
                nxt[k] -= v / den
                nxt[k+1] += v*q / den
            basis = nxt
        for k, v in enumerate(basis):
            out[k] += values[i] * v
    return out


def lagrange_bound(y, m):
    return F((2*y*(y+1))**m, factorial(m))


def finite_sufficient(y, q, m):
    """Exact sufficient interpolation bound, not a finite-energy rejection."""
    return (2*y)**(8*m) <= q


def rejected_family(c):
    """Only asymptotic schedule families with the stated scope are excluded."""
    if (c.get('basis') != 'primorial_divisors' or
            c.get('variable') != 'd/Q' or c.get('multiplier') != '-mu' or
            c.get('corrections') != 'finite_k_ge_Q'):
        return False
    policy = c.get('degree_policy')
    if policy == 'fixed':
        return True
    if policy == 'eventual_log_ratio_upper_bound':
        try:
            ratio = F(c['ratio'])
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            return False
        return 0 <= ratio < F(1,2)
    return False


def rank_candidates(candidates):
    """Keep neural scores heuristic; the rejected list is a family-level label."""
    allowed, rejected = [], []
    for c in candidates:
        (rejected if rejected_family(c) else allowed).append(c)
    return sorted(allowed, key=lambda c: c['score'], reverse=True), rejected


def audit(nodes):
    seen = {}
    for node in nodes:
        assert node['id'] not in seen and set(node['deps']) <= seen.keys()
        if node['status'] != 'open':
            assert all(seen[d] != 'open' for d in node['deps'])
        seen[node['id']] = node['status']


class Checks(unittest.TestCase):
    def test_exact_interpolation(self):
        ps = [2,3,5,7,11,13,17,19]
        for m in range(8):
            primes = ps[:m+1]
            a = [F((-1)**j*(j+2),j+1) for j in range(m+1)]
            values = [sum(v*F(1,p)**j for j,v in enumerate(a)) for p in primes]
            self.assertEqual(interpolate(primes, values), a)
            for i in range(m+1):
                basis = interpolate(primes, [F(i==j) for j in range(m+1)])
                norm = sum(map(abs, basis))
                self.assertEqual(norm, F(primes[i]**m * prod(p+1 for j,p in enumerate(primes) if i!=j), prod(abs(p-primes[i]) for j,p in enumerate(primes) if i!=j)))
                self.assertLessEqual(norm, F((primes[-1]*(primes[-1]+1))**m,factorial(i)*factorial(m-i)))
            self.assertLessEqual(sum(map(abs,a)), lagrange_bound(primes[-1],m)*max(map(abs,values)))

    def test_factorial_and_finite_threshold(self):
        for y in (3,5,11,29,101):
            for m in range(y+1):
                bound = lagrange_bound(y,m)
                self.assertLessEqual(bound, (2*y)**(2*m))
                q = (2*y)**(8*m)
                self.assertTrue(finite_sufficient(y,q,m))
                self.assertLessEqual(bound**4,q)
                self.assertFalse(finite_sufficient(y,q-1,m))

    def test_scope_and_ranking(self):
        base = dict(basis='primorial_divisors',variable='d/Q',multiplier='-mu',corrections='finite_k_ge_Q',degree_policy='eventual_log_ratio_upper_bound',ratio='49/100',score=100)
        cases = [base, dict(base,degree_policy='fixed'), dict(base,ratio='1/2',score=8), dict(base,variable='log(d)/log(Q)',score=9), dict(base,corrections='arbitrary',score=7), dict(base,degree_policy='unknown',score=6), dict(base,ratio='invalid',score=5)]
        allowed,rejected = rank_candidates(cases)
        self.assertEqual(rejected,cases[:2])
        self.assertEqual([c['score'] for c in allowed],[9,8,7,6,5])

    def test_dependency_graph(self):
        path = Path(__file__).resolve().parents[1]/'data/research033-dependencies.json'
        data = json.loads(path.read_text())
        audit(data['nodes'])
        self.assertEqual(data['negative_examples'][0]['reason'],'degree_obstruction')


if __name__ == '__main__':
    unittest.main(verbosity=2)
