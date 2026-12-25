"""Non-rigorous exploratory computation of xi coefficients, not a proof."""
import mpmath as m

print('mpmath', m.__version__)
for dps in (40,65):
    m.mp.dps=dps
    def xi(s): return s*(s-1)/2*m.pi**(-s/2)*m.gamma(s/2)*m.zeta(s)
    coeff=m.taylor(xi,m.mpf('0.5'),12)
    g=[m.factorial(n)*coeff[2*n] for n in range(7)]
    p=[1-g[n]*g[n+2]/g[n+1]**2 for n in range(5)]
    print(dps,'deficits',[m.nstr(x,15) for x in p])
    print('differences',[m.nstr(abs(1/m.sqrt(p[n])-1/m.sqrt(p[n+1])),15) for n in range(4)])
