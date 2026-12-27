"""Independent rational sign verifier for a JSON certificate from the JS engine.
Does not independently verify the integration or transcendental enclosures.
"""
import json, sys
from fractions import Fraction as F
from math import comb


def verify(cert):
    scale = 2**128
    g = [(F(int(a), scale), F(int(b), scale)) for a, b in cert['exact']]
    assert all(0 < a <= b for a,b in g)
    signs = 0
    for row in cert['tests']:
        d,n = row['d'],row['n']
        pts = row['points']
        assert len(pts)==d+1 and all(pts[i][0]<pts[i+1][0] and pts[i][1]==-pts[i+1][1] for i in range(d))
        for x,s in pts:
            lo=hi=F(0)
            for j in range(d+1):
                v=comb(d,j)*x**j
                a,b=g[n+j]
                lo+=min(v*a,v*b)
                hi+=max(v*a,v*b)
            assert (lo>0 if s==1 else hi<0) and s in (-1,1)
            signs+=1
    variance=[]
    for n in range(1,len(g)-1):
        # Var(X)/E(X)^2 = M[n-1]*M[n+1]/M[n]^2 - 1
        # M[n] = (2*n)!/n! * gamma[n].
        upper=F(2*n+1,2*n-1)*g[n-1][1]*g[n+1][1]/g[n][0]**2-1
        threshold=F(2,2*n-1)
        assert upper<threshold
        variance.append({'n':n,'upper':float(upper),'threshold':float(threshold)})
    return {'polynomials':len(cert['tests']),'signs':signs,'variance':variance}

if __name__=='__main__':
    print(json.dumps(verify(json.load(sys.stdin)),indent=2))
