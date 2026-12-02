"""Exact finite-prefix dual certificates for restricted residue support; not RH."""
from fractions import Fraction as F
import unittest


def mu(n):
    if n == 1:
        return 1
    return -sum(mu(d) for d in range(1, n) if n % d == 0)


def row(m, K):
    return [F((mu(m//j) if m % j == 0 else 0)
              - (mu(m//(j+1)) if m % (j+1) == 0 else 0))
            for j in range(1, K+1)]


def solve(B, y):
    a = [list(map(F, r))+[F(v)] for r, v in zip(B, y)]
    for j in range(len(a)):
        p = next(i for i in range(j, len(a)) if a[i][j])
        a[j], a[p] = a[p], a[j]
        v = a[j][j]
        a[j] = [x/v for x in a[j]]
        for i in range(len(a)):
            if i != j:
                v = a[i][j]
                a[i] = [x-v*z for x,z in zip(a[i], a[j])]
    return [r[-1] for r in a]


def certificate(K, missing):
    assert len(set(missing)) == len(missing) and all(2 <= m <= K for m in missing)
    A = [row(m, K) for m in missing]
    y = [F(mu(m)) for m in missing]
    weights_inv = [j*(j+1) for j in range(1, K+1)]
    B = [[sum(a*b*w for a,b,w in zip(u,v,weights_inv)) for v in A] for u in A]
    q = solve(B, y)
    r = [w*sum(a[j]*v for a,v in zip(A,q)) for j,w in enumerate(weights_inv)]
    return sum((a*b for a,b in zip(y,q)), F(0)), list(map(F,r))


def residual(c, n):
    return 1-sum((F(v)*F(n % k,k) for k,v in c.items()), F(0))


def energy(r):
    return sum((F(v)**2/F(j*(j+1)) for j,v in enumerate(r,1)), F(0))


def realize(r, L):
    K = len(r)
    assert L > K
    c = {m: sum(a*b for a,b in zip(row(m,K),r))-mu(m) for m in range(2,K+1)}
    c[L] = L*(1-r[0]-sum((v/k for k,v in c.items()), F(0)))
    return c


class Checks(unittest.TestCase):
    def test_single_missing(self):
        self.assertEqual(certificate(6,[6])[0], F(1,92))
        self.assertEqual(certificate(2,[2])[0], F(1,14))
        self.assertEqual(certificate(4,[4])[0], F(0))

    def test_prime_formula(self):
        for missing in ([3],[5,7],[3,5,7,11],[11,13,17,19]):
            S = sum(F(1,p*p) for p in missing)
            self.assertEqual(certificate(max(missing),missing)[0], S/(2*(1+S)))

    def test_exact_realization(self):
        for K in range(2,13):
            for missing in ([],list(range(2,K+1)),list(range(2,K+1,2)),[K]):
                bound,r = certificate(K,missing)
                c = realize(r,K+3)
                self.assertTrue(all(c[m] == 0 for m in missing))
                self.assertEqual([residual(c,n) for n in range(1,K+1)],r)
                self.assertEqual(energy(r),bound)
                d = {k:F((-1)**k,k) for k in range(2,K+1) if k not in missing}
                self.assertGreaterEqual(energy([residual(d,n) for n in range(1,K+1)]),bound)

    def test_prefix_failure(self):
        for K in range(2,13):
            L = K+1
            c = realize([F(0)]*K,L)
            base = residual(c,L)
            t = L*(L+1)+abs(base)
            c[L] += t
            c[2*L] = -2*t
            self.assertTrue(all(residual(c,n) == 0 for n in range(1,K+1)))
            self.assertGreaterEqual(residual(c,L)**2/F(L*(L+1)),L*(L+1))

    def test_nested_certificates(self):
        last = F(0)
        for missing in ([6],[6,10],[6,10,14],[6,10,14,15],[6,10,14,15,21]):
            bound,_ = certificate(max(missing),missing)
            self.assertGreaterEqual(bound,last)
            last = bound


if __name__ == '__main__':
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Checks)).wasSuccessful():
        raise SystemExit(1)
    for missing in ([6],[6,10],[6,10,14],[6,10,14,15],[6,10,14,15,21]):
        b,_ = certificate(max(missing),missing)
        print(missing,b,float(b))
