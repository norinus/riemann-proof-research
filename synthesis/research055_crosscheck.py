"""Independent finite witness check. Requires sympy==1.14.0."""
from math import comb, factorial
import sympy as s

assert s.__version__ == '1.14.0'
x = s.symbols('x')
g = [s.Rational(61,40) + sum(s.Rational(comb(n,k)*factorial(k),factorial(2*k))
                            for k in range(n+1)) for n in range(5)]
cases = [(2,0,19,120,2),(2,1,907,3600,2),(2,2,18677,50400,2),
         (3,0,997,2560000,3),(3,1,1415941,501760000,3),
         (4,0,-54707,47416320000,2)]
for d,n,a,b,r in cases:
    p = s.Poly(sum(comb(d,k)*g[n+k]*x**k for k in range(d+1)),x)
    assert s.discriminant(p)==s.Rational(a,b)
    assert p.count_roots(-s.oo,s.oo)==r
print('12 exact discriminant and real-root-count assertions passed')
