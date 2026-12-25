"""Exact finite cubic Jensen tests; no certification of RH. Python standard library."""
from fractions import Fraction as Q
from math import comb, factorial


def discriminant(A, B, C, D):
    return B*B*C*C-4*A*C**3-4*B**3*D-27*A*A*D*D+18*A*B*C*D


def determinant(rows):
    m = [[Q(x) for x in row] for row in rows]
    d = Q(1)
    for i in range(len(m)):
        j = next((j for j in range(i, len(m)) if m[j][i]), None)
        if j is None:
            return Q(0)
        if i != j:
            m[i], m[j] = m[j], m[i]
            d = -d
        p = m[i][i]
        d *= p
        for j in range(i+1, len(m)):
            t = m[j][i]/p
            for k in range(i+1, len(m)):
                m[j][k] -= t*m[i][k]
            m[j][i] = 0
    return d


def resultant_discriminant(A, B, C, D):
    return -determinant([[A,B,C,D,0],[0,A,B,C,D],
                         [3*A,2*B,C,0,0],[0,3*A,2*B,C,0],
                         [0,0,3*A,2*B,C]])/A


def gamma(n, c, t):
    return c*(t/2)**n+sum((Q(comb(n,k)*factorial(k),factorial(2*k))*(t/2)**(n-k)
                          for k in range(n+1)), Q(0))


def run():
    counts = dict(factor=0, resultant=0, reciprocal=0, boundary=0, witness=0)
    # Include deficits that are rational squares, so the reciprocal test is exact.
    for i in range(2,22):
        for j in range(2,22):
            p,q = Q(1,i*i),Q(1,j*j)
            a,b = 1-p,1-q
            A,B,C,D = a*a*b,3*a,Q(3),Q(1)
            d = discriminant(A,B,C,D)
            assert d == 27*a*a*(4*p*q-(1-a*b)**2)
            counts['factor'] += 1
            assert d == resultant_discriminant(A,B,C,D)
            counts['resultant'] += 1
            assert (d >= 0) == (abs(i-j)<=1)
            counts['reciprocal'] += 1
    for i in range(1,21):
        b = Q(i,20)
        assert discriminant(b,3,3,1)==-27*(1-b)**2
        assert discriminant(b*b,3*b,3,1)==-27*b*b*(1-b)**2
        counts['boundary'] += 2
    for c,t,expected,gap,disc in [
        (Q(2),Q(1),[Q(3),Q(2),Q(4,3),Q(53,60)],Q(0),Q(-3,400)),
        (Q(19,10),Q(2),[Q(29,10),Q(17,5),Q(239,60),Q(559,120)],Q(1,120),Q(-923,160000))]:
        g = [gamma(n,c,t) for n in range(4)]
        assert g==expected
        counts['witness'] += 1
        assert g[1]**2-g[0]*g[2]==gap
        counts['witness'] += 1
        args=(g[3],3*g[2],3*g[1],g[0])
        assert discriminant(*args)==resultant_discriminant(*args)==disc<0
        counts['witness'] += 1
    c,t=Q(19,10),Q(2)
    for k in range(-100,101):
        x=Q(k,100)
        assert t*(c+x)**2+c*x+1 >= Q(18,25)
        counts['witness'] += 1
    print(counts, 'total', sum(counts.values()))

if __name__ == '__main__':
    run()
