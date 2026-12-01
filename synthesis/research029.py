"""Exact periodic objective optimizer and a wrong-objective barrier (not RH)."""
from fractions import Fraction as F
from math import gcd, lcm
import unittest


def arithmetic(N):
    """Divisor inversion: phi and Jordan J2, without factoring."""
    phi = list(range(N+1))
    j2 = [k*k for k in range(N+1)]
    for d in range(1, N+1):
        for k in range(2*d, N+1, d):
            phi[k] -= phi[d]
            j2[k] -= j2[d]
    return phi, j2


def to_z(c, N):
    return {d: sum((F(c.get(k, 0))/k for k in range(d, N+1, d)), F(0))
            for d in range(2, N+1)}


def from_z(z, N):
    c = {}
    for d in range(N, 1, -1):
        c[d] = d*(z[d]-sum((c[k]/k for k in range(2*d, N+1, d)), F(0)))
    return c


def optimum(N):
    assert N >= 2
    phi, j2 = arithmetic(N)
    S = sum((F(phi[d]**2, j2[d]) for d in range(2, N+1)), F(0))
    t = 1/(1+3*S)
    z = {d: 6*t*F(phi[d], j2[d]) for d in range(2, N+1)}
    return from_z(z, N), z, t


def period_objective(c):
    mean = 1-sum((F(v)*F(k-1, 2*k) for k,v in c.items()), F(0))
    return mean**2+sum((F(a)*F(b)*F(gcd(i,j)**2-1, 12*i*j)
                        for i,a in c.items() for j,b in c.items()), F(0))


def residual(c, n):
    return 1-sum((F(v)*F(n % k,k) for k,v in c.items()), F(0))


def masses(c):
    return (sum(map(abs,c.values()), F(0)),
            sum((abs(v)/k for k,v in c.items()), F(0)))


def error_interval(c, M):
    """Finite rational lower and upper bounds for the actual weighted E."""
    lo = sum((residual(c,n)**2/F(n*(n+1)) for n in range(1,M+1)), F(0))
    R,_ = masses(c)
    return lo, lo+(1+R)**2/(M+1)


class Checks(unittest.TestCase):
    def test_divisor_identities(self):
        phi,j2 = arithmetic(100)
        for k in range(1,101):
            self.assertEqual(sum(phi[d] for d in range(1,k+1) if k%d==0),k)
            self.assertEqual(sum(j2[d] for d in range(1,k+1) if k%d==0),k*k)
            self.assertEqual(phi[k],sum(gcd(a,k)==1 for a in range(1,k+1)))
            self.assertGreater(j2[k],0)

    def test_diagonal_and_completion(self):
        for N in range(2,25):
            phi,j2 = arithmetic(N)
            best,zstar,t = optimum(N)
            self.assertEqual(to_z(best,N),zstar)
            self.assertEqual(period_objective(best),t)
            for shift in (F(-2,3),F(0),F(1,5)):
                c = {k:v+shift*F((-1)**k,k) for k,v in best.items()}
                z = to_z(c,N)
                diff = {d:z[d]-zstar[d] for d in z}
                gap = sum((F(phi[d])*diff[d] for d in diff), F(0))**2/4
                gap += sum((F(j2[d],12)*v*v for d,v in diff.items()), F(0))
                self.assertEqual(period_objective(c),t+gap)
                self.assertEqual(from_z(z,N),c)

    def test_direct_period(self):
        for N in range(2,9):
            c,_,t = optimum(N)
            p=lcm(*range(2,N+1))
            self.assertEqual(sum((residual(c,n)**2 for n in range(p)), F(0))/p,t)

    def test_mass_and_pointwise_bounds(self):
        for N in range(2,101):
            c,_,t = optimum(N)
            R,Rw=masses(c)
            H=sum((F(1,j) for j in range(1,N+1)),F(0))
            self.assertLessEqual(R,F(21,2)*N*t)
            self.assertLessEqual(Rw,6*t*H**2)
            if N>=8:
                self.assertLessEqual(t,F(64,3*N))
                self.assertLessEqual(R,224)
            for n in (1,2,5,10):
                self.assertLessEqual(abs(1-residual(c,n)),min(R,n*Rw))

    def test_error_interval(self):
        for N in (2,4,8):
            c,_,_=optimum(N)
            lo,hi=error_interval(c,128)
            lo2,hi2=error_interval(c,256)
            self.assertLessEqual(lo,lo2)
            self.assertLessEqual(hi2,hi)
            self.assertGreaterEqual(hi,lo)


if __name__ == '__main__':
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Checks)).wasSuccessful():
        raise SystemExit(1)
    for N in (2,4,8,16,32,64):
        c,_,t=optimum(N)
        R,Rw=masses(c)
        print(f'N={N} A_min={float(t):.9f} r1={float(residual(c,1)):.9f} R={float(R):.9f} Rw={float(Rw):.9f} E_lower_r1={float(residual(c,1)**2/2):.9f}')
