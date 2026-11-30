"""Exact finite dual certificates for coefficient mass; not an RH proof."""
from fractions import Fraction as F
from math import ceil
import unittest


def mobius(n):
    m, sign, p = n, 1, 2
    while p*p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            sign = -sign
        p += 1
    return -sign if m > 1 else sign


def residual(c, n):
    return 1-sum((F(v)*F(n % k, k) for k,v in c.items()), F(0))


def witness(K, weighted=False):
    """B_d=sum_{2<=n<=K,d|n} q_n*mu(n/d), q_n=mu(n)[/n]."""
    assert K >= 2
    mu = [0]+[mobius(n) for n in range(1,K+1)]
    B = [F(0)]*(K+2)
    S = F(0)
    for n in range(2,K+1):
        q = F(mu[n], n if weighted else 1)
        S += q*mu[n]
        for d in range(1,n+1):
            if n % d == 0:
                B[d] += q*mu[n//d]
    a = [B[j]-B[j+1] for j in range(1,K+1)]
    D = sum((v*v*j*(j+1) for j,v in enumerate(a,1)), F(0))
    assert D > 0
    return S, a, D


def certificate(c, K, weighted=False):
    S,a,D = witness(K,weighted)
    R = sum((abs(F(v))/(k if weighted else 1) for k,v in c.items()), F(0))
    return max(F(0),S-R)**2/D


class Checks(unittest.TestCase):
    def test_exact_dual_identity(self):
        cases = [{}, {2:F(2)}, {2:F(-3,2),3:F(5,7),7:F(2,3)}, {23:F(9,4)}]
        for c in cases:
            for K in range(2,31):
                for weighted in (False,True):
                    S,a,D = witness(K,weighted)
                    lhs = S+sum((F(mobius(n),n if weighted else 1)*c.get(n,0) for n in range(2,K+1)), F(0))
                    rhs = sum((v*residual(c,j) for j,v in enumerate(a,1)), F(0))
                    E = sum((residual(c,j)**2/F(j*(j+1)) for j in range(1,K+1)), F(0))
                    self.assertEqual(lhs,rhs)
                    self.assertLessEqual(rhs*rhs,D*E)
                    self.assertLessEqual(certificate(c,K,weighted),E)

    def test_elementary_bounds(self):
        for K in range(2,101):
            S,_,D = witness(K)
            self.assertGreaterEqual(S+1,F(K,4))
            self.assertLessEqual(D,K*K*(4*K+1))
            S,_,D = witness(K,True)
            H = sum((F(1,j) for j in range(1,K+1)),F(0))
            self.assertGreaterEqual(S+1,H/4)
            self.assertLessEqual(D,40*K)

    def test_uniform_mass_barrier(self):
        for c in ({}, {2:F(2)}, {2:F(-1,3),5:F(5,7)}, {100:F(1,2)}):
            R = sum((abs(F(v)) for v in c.values()),F(0))
            K = ceil(12*(R+1))
            b = certificate(c,K)
            self.assertGreaterEqual(b,1/(36*(48*R+53)))

    def test_signed_witness_outperforms_coarse_bound(self):
        S,_,D = witness(100)
        self.assertEqual(S,60)
        self.assertLess(D,100**2*(4*100+1))
        self.assertGreater(certificate({2:F(2)},100),(S-2)**2/(100**2*(4*100+1)))


if __name__ == '__main__':
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Checks)).wasSuccessful():
        raise SystemExit(1)
    for K in (20,50,100,200):
        S,_,D = witness(K)
        print(f'K={K} S={S} D={D} E_lower(R<=2)={float((S-2)**2/D):.12g}')
