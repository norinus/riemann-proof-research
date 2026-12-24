from math import isqrt, prod


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def run():
    ps = [p for p in range(2, 200001) if is_prime(p)]
    ks = []
    for p in ps:
        n = p**3
        k = isqrt(isqrt(n))
        if k**4 < n:
            k += 1
        assert (k-1)**4 < n <= k**4
        ks.append(k)
    cases = [(1,32,32768,3512,213),(1,64,65536,6542,1096),
             (1,64,100000,9592,2061),(1,64,200000,17984,6394),
             (2,64,200000,17984,4733)]
    for b,L,R,count,q in cases:
        subset = [k for p,k in zip(ps,ks) if p <= R]
        assert len(subset) == count
        u,v = prod(k-1 for k in subset),prod(subset)
        top = (L**3-(11*b+9)*L**2-18*(b+1)*L-1)*v
        bot = 6*L**3*u
        assert q*bot <= top < (q+1)*bot
    assert 7**4 < 2*6**4
    print({'root_checks':len(ks),'case_checks':2*len(cases),'zeta_constant_checks':1})


if __name__ == '__main__':
    run()
