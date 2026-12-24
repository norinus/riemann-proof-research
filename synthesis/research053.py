"""Exact rational checks for Gaussian-mixture counterexample; not an RH proof."""
from fractions import Fraction as Q
def run():
    checks=0
    for k in range(-100,101):
        c=Q(k,100)
        assert (2+c)**2+2*c+1==(c+1)*(c+5)>=0
        checks+=1
    for a in range(1,21):
        for b in range(1,21):
            p,q,r=Q(a,a+b+1),Q(b,a+b+1),Q(1,a+b+1)
            variance=p+r-(r-p)**2
            assert 0<=variance<1
            checks+=1
    # w=-2+sqrt(3), arithmetic in Q(sqrt(3)).
    def mul(x,y): return (x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
    for w in [(-2,1),(-2,-1)]:
        sq=mul(w,w)
        assert (sq[0]+4*w[0]+1,sq[1]+4*w[1])==(0,0)
        checks+=1
    print(f"{checks} exact checks passed")
if __name__=="__main__": run()
