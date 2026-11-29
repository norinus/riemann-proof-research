"""Exact rational periodic-tail certificates; not an RH proof."""
from fractions import Fraction as F
from math import gcd, lcm


def f(n, k):
    return F(n % k, k)


def mean(k):
    return F(k - 1, 2*k)


def cov(i, j):
    return F(gcd(i, j)**2 - 1, 12*i*j)


def mean_square(c):
    return (1-sum((v*mean(k) for k,v in c.items()), F(0)))**2 + sum(
        (a*b*cov(i,j) for i,a in c.items() for j,b in c.items()), F(0))


def discrepancy(i, j, m, a, b=F(0)):
    """Centered prefix extrema of a*f_i+b*f_i^2 or a*f_i*f_j."""
    p = i if j is None else lcm(i,j)
    avg = (a*mean(i)+b*(mean(i)**2+cov(i,i)) if j is None
           else a*(mean(i)*mean(j)+cov(i,j)))
    s = lo = hi = F(0)
    for t in range(1,p+1):
        n = m+t
        u = f(n,i)
        s += (a*u+b*u*u if j is None else a*u*f(n,j))-avg
        lo, hi = min(lo,s), max(hi,s)
    assert s == 0
    return lo, hi


def tail_interval(c, m):
    assert m >= 0 and all(k >= 2 for k in c)
    lo = hi = F(0)
    for i,a in sorted(c.items()):
        x,y = discrepancy(i,None,m,-2*a,a*a)
        lo,hi = lo+x,hi+y
        for j,b in sorted(c.items()):
            if i < j and a*b:
                x,y = discrepancy(i,j,m,2*a*b)
                lo,hi = lo+x,hi+y
    center = mean_square(c)/(m+1)
    w = F(1,(m+1)*(m+2))
    cap = max(abs(1-sum((v*F(k-1,k) for k,v in c.items() if v>0),F(0))),
              abs(1-sum((v*F(k-1,k) for k,v in c.items() if v<0),F(0))))**2/(m+1)
    return max(F(0),center+lo*w), min(cap,center+hi*w)


def residual(n,c):
    return 1-sum((v*f(n,k) for k,v in c.items()),F(0))


def self_test():
    import unittest
    class Checks(unittest.TestCase):
        def test_covariance(self):
            for i in range(2,18):
                for j in range(2,18):
                    p=lcm(i,j)
                    self.assertEqual(sum(((f(n,i)-mean(i))*(f(n,j)-mean(j)) for n in range(p)),F(0))/p,cov(i,j))
        def test_period_mean(self):
            for c in ({2:F(2)}, {2:F(1),3:F(1),4:F(-1,2)}, {3:F(-2),5:F(3,2),7:F(1,3)}):
                p=lcm(*c)
                self.assertEqual(sum((residual(n,c)**2 for n in range(p)),F(0))/p,mean_square(c))
        def test_nested_tail(self):
            for c in ({2:F(2)}, {2:F(1),3:F(1),4:F(-1,2)}, {3:F(-2),5:F(3,2),7:F(1,3)}):
                for m in (0,7,31,128):
                    lo,hi=tail_interval(c,m)
                    q=m+128
                    part=sum((residual(n,c)**2/(n*(n+1)) for n in range(m+1,q+1)),F(0))
                    a,b=tail_interval(c,q)
                    self.assertLessEqual(lo,hi)
                    self.assertLessEqual(lo,part+b)
                    self.assertLessEqual(part+a,hi)
        def test_alternating(self):
            for m in (0,1,10,101):
                lo,hi=tail_interval({2:F(2)},m)
                self.assertEqual(hi-lo,F(1,2*(m+1)*(m+2)))
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Checks)).wasSuccessful():
        raise SystemExit(1)
    for m in (32,128,512):
        lo,hi=tail_interval({2:F(2)},m)
        print(f'M={m}: [{float(lo):.12g}, {float(hi):.12g}], width={float(hi-lo):.12g}')


if __name__ == '__main__':
    self_test()
