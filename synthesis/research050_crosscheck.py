from fractions import Fraction as F
from math import gcd, prod


def primes(y):
    return [k for k in range(2, y + 1)
            if all(k % d for d in range(2, 1 + int(k ** 0.5)))]


def main():
    checks = 0
    for y in (2, 3, 5, 7, 11):
        ps = primes(y)
        M = prod(ps)
        a = prod((F(p-1, p) for p in ps), start=F(1))
        for m in (2, 3, 5):
            total = F(0)
            for j in range(1, 41):
                rough_count = sum(gcd(k, M) == 1 for k in range(1, j+1))
                v = m * (a*j - rough_count)
                for n in range(m*j, m*(j+1)):
                    total += v*v / (n*(n+1))
            block_sum = sum((m*(a*j - sum(gcd(k, M) == 1 for k in range(1, j+1)))**2 / (j*(j+1)) for j in range(1, 41)), F(0))
            assert total == block_sum
            checks += 1
    lower = []
    for y in (125, 216, 343, 512, 1000):
        a = prod((F(p-1, p) for p in primes(y)), start=F(1))
        m = 2
        n0 = m*((y+1)//2)
        n1 = m*y
        L = sum((m*m*(a*(n//m)-1)**2 / (n*(n+1)) for n in range(n0, n1)), F(0))
        assert L >= m*y*a*a/24
        assert 216*y*a**3 >= 1
        lower.append((y, int(L*10**6)/10**6))
        checks += 2
    print({'checks': checks, 'prefix_norm_sq_lower_floor_6dp': lower})


if __name__ == '__main__':
    main()
