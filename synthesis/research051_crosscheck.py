from fractions import Fraction as F
from math import gcd, isqrt, prod


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def sieve_pi(n):
    flags = bytearray(b'\x01') * (n + 1)
    flags[:2] = b'\x00\x00'
    for p in range(2, isqrt(n) + 1):
        if flags[p]:
            flags[p*p:n+1:p] = bytes((n-p*p)//p+1)
    return sum(flags)


def run():
    checks = 0
    for Y, Z in [(11, 22), (24, 48), (32, 64), (64, 128), (128, 256)]:
        primes = [p for p in range(2, Z+1) if prime(p)]
        M = [prod(p for p in primes if p <= y) for y in (Y, Z)]
        alpha = [prod(F(p-1,p) for p in primes if p <= y) for y in (Y,Z)]
        a = -alpha[1] / (alpha[0]-alpha[1])
        assert a*alpha[0]+(1-a)*alpha[1] == 0
        checks += 1
        counts = [[0],[0]]
        for j in range(1,5*Z):
            for i in range(2):
                counts[i].append(counts[i][-1]+int(gcd(j,M[i])==1))
        h = lambda j: -(a*counts[0][j]+(1-a)*counts[1][j])
        P = sum(prime(p) for p in range(3*Z+1,4*Z+1))
        energy = sum(h(j)**2/F(j*(j+1)) for j in list(range((Y+1)//2,Y+1))+list(range(2*Z,3*Z))+list(range(4*Z,5*Z)))
        assert energy >= F(P*P,60*Z)
        checks += 1
        for j in range(2*Z,3*Z):
            assert h(j+2*Z)-h(j) == -sum(prime(p) for p in range(j+1,j+2*Z+1))
            checks += 1
    expected = [(100,30,'101/6200'),(1000,224,'621/3100'),(10000,1780,'98997/77500'),(100000,14853,'220611113/24800000')]
    for Y, P0, lower0 in expected:
        Z = 2*Y
        P = sieve_pi(4*Z)-sieve_pi(3*Z)
        lower = max(F(0),F(P*P)/(F(32*Z*Z,Y)+60*Z)-F(2,Y))
        assert (P, str(lower)) == (P0, lower0)
        checks += 1
    print({'exact_checks': checks})


if __name__ == '__main__':
    run()
