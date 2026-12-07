# 연구 035 — 로그 이차다항식의 경계 모멘트 장애 정리
2026-12-07. Independent RH proof incomplete. Starting HEAD 5fca662f73e38abe0d01578ade4acf8a204481cf; inspected eight recent commits, research034 note/code/graph/Lean and neural/model.py.

## Theorem (human derivation, not formal or independently refereed)
Let integer y tend to infinity and Q=prod_{p<=y}p. For 1<d|Q set c_d=-mu(d)P(log d), P(z)=a+bz+cz^2 with arbitrary real parameters depending on y (equivalent to degree <=2 in log(d)/log Q). Allow arbitrary additional finitely supported real corrections h_k at k>=Q, additive at Q. No other moduli. Put f_k(n)=(n mod k)/k, r(n)=1-sum total coefficients times f_k(n), E=sum_{n>=1}r(n)^2/[n(n+1)]. Then the infimum of E over this family tends to 1. In fact, for each fixed A>0, all candidates with E<=1 satisfy a,b,c,t=O_A((log y)^(-A)), where t is defined below. No a priori bounds on parameters or correction mass. This does not exclude arbitrary quadratic identities or prove RH.

## 1. Exact boundary identity
Put S=sum_{d|Q} mu(d)P(log d)/d, t=S-sum_{k>=Q}h_k/k. For n<Q:
    r(n)=1+tn-sum_{d|Q}mu(d)P(log d)floor(n/d).
The standard convolution identity (mu log^2)*1=Lambda*Lambda-Lambda log follows directly by factorization: at p^e the left side equals -(log p)^2, at p^e q^f equals 2 log p log q, at 1 or at integers with >=3 distinct prime divisors equals 0. The right side has the same values. Together with (mu log)*1=-Lambda and mu*1=epsilon this yields
    T(x)=sum_{n<=x}[(Lambda*Lambda)(n)-Lambda(n)log n].
For n<min(2y,Q), the only omitted squarefree d<=n not dividing Q are primes p>y, with floor(n/p)=1 and mu(p)=-1. Consequently
    r(n)=1-a+tn+b psi(n)-c T(n)-B(n), 
    B(n)=sum_{y<p<=n}P(log p).                            (1)
B=0 for n<=y. At p=2,3,5 and y>=5 sufficiently large, r(p)-r(p-1)=t+b log p+c log^2 p. For E<=1, |r(j)|<=sqrt(j(j+1)) at each fixed j, so the invertible three-point Vandermonde matrix bounds t,b,c uniformly; r(1)=1-a+t bounds a. No RH premise.

## 2. Strong unconditional PNT and a cancellation lemma
Use the classical de la Vallee Poussin unconditional error term, not a RH-strength estimate: for every fixed A>0,
    psi(x)=x+O_A(x/log^A x), pi(x)=li(x)+O_A(x/log^A x).
References below. Partial summation gives
    H(x)=sum_{n<=x}Lambda(n)/n = log x + kappa + O_A(log^(-A) x).
Indeed H(x)=psi(x)/x+integral_1^x psi(u)/u^2 du; write psi(u)=u+e(u), and take kappa=1+integral_1^infty e(u)/u^2 du. The integral converges and the tail has arbitrary inverse-log decay (use the PNT estimate with A+2). Identification of kappa with -gamma is unnecessary.
Dirichlet hyperbola with h=floor(sqrt x) gives exactly
    sum_{n<=x}(Lambda*Lambda)(n)=2 sum_{m<=h}Lambda(m)psi(x/m)-psi(h)^2.
Here x/m>=sqrt x, so replacing psi(x/m) by x/m gives error O_A(x/log^A x), using H(h)=O(log x) and a stronger log exponent in the PNT. Also psi(h)^2=x+O_A(x/log^A x) and log h=0.5 log x+O(x^-1/2). Therefore the convolution sum is x log x+(2 kappa-1)x+O_A(x/log^A x).
Partial summation similarly gives sum_{n<=x}Lambda(n)log n=x log x-x+O_A(x/log^A x) (increase the log exponent as needed, split integration at sqrt x). Subtraction gives the key cancellation:
    T(x)=2 kappa x+O_A(x/log^A x).                        (2)

## 3. Early block
Write L=log y. For any fixed interval [u y,v y] with 0<u<v, the sum of weights 1/[n(n+1)] over its integer points is comparable to 1/y. Thus for every E<=1 candidate some n in that interval has |r(n)|=O(sqrt y). On [y/2,y], (1),(2), PNT and the bounded parameters imply at such a point
    t+b-2 kappa c=O_A(L^-A) for every fixed A.
It follows uniformly for all n in [y,2y) (and Q>2y for large y, by PNT) that
    1-a+tn+b psi(n)-c T(n)=O_A(y/L^A).                     (3)
This removes the unknown linear drift without needing the far-Q block or Mertens product theorem.

## 4. Three boundary blocks and moment matrix
Choose one low-residual point n_i from each integer block [9y/8,5y/4], [11y/8,3y/2], [13y/8,7y/4] by the weight argument, and v_i=n_i/y. Then B(n_i)=O_A(y/L^A) by (1),(3).
Write the shifted polynomial
    P(L+z)=U+Vz+Wz^2,
    U=a+bL+cL^2, V=b+2cL, W=c.
Partial summation of the prime sum, using pi(x)=li(x)+O_A(x/log^A x), yields uniformly for y<=n<=2y
    B(n)=y integral_1^(n/y) [U+V log u+W(log u)^2]/(L+log u) du
          +O_A(y/L^A).                                    (4)
Indeed P(log x)=O(L^2), its derivative in x is O(L/y) on [y,2y], since a,b,c are bounded. The two endpoint errors and the integrated error are therefore absorbed by taking a stronger PNT exponent. This estimate does not assume the shifted coefficients already tend to zero.
Define M_ij=integral_1^v_i [L/(L+log u)](log u)^j du for i=1,2,3, j=0,1,2. By (4), M(U,V,W)^T=O_A(L^-A) (increase the exponent by one to account for multiplying by L/y).
Subtract consecutive rows, using original preceding rows; determinant unchanged. The three rows now integrate over I_1=[1,v_1], I_2=[v_1,v_2], I_3=[v_2,v_3]. Multilinearity and the Vandermonde determinant give
    det M=integral_(I1 x I2 x I3) prod_i[L/(L+log u_i)]
           prod_(i<j)(log u_j-log u_i) du_1 du_2 du_3 >0.   (5)
For L>=1 the weights are bounded below by 1/(1+log 2). The unweighted determinant is a continuous strictly positive function of the endpoints on the compact product of the three separated v_i ranges; hence it has a positive minimum. Entries are bounded above as well. By the adjugate formula, M^(-1) is uniformly bounded, even when the selected n_i vary with the candidate.
Therefore U,V,W=O_A(L^-A) for every fixed A. Undo the shift, a=U-LV+L^2 W, b=V-2LW, c=W, increasing A by two if needed. This yields a,b,c=O_A(L^-A), and the early-block relation implies t=O_A(L^-A). All uniform for E<=1.

## 5. Conclusion and scope
For every fixed n, (1) now gives r(n)->1 uniformly over E<=1. For fixed K, the energy infimum has liminf >=sum_{n=1}^K 1/[n(n+1)]=K/(K+1), since the zero coefficient candidate has E=1 and E>1 cannot improve the infimum. Let K tend to infinity. The infimum tends to 1.
Unlike Research034, this derivation does not use a special nonzero Mertens constant or a far block. It uses a three-row moment determinant at the prime boundary and the stronger, but unconditional, classical PNT error. Degree >=3 would require a separate summatory convolution estimate; not inferred here. No novelty priority or independent referee claim. RH still open within this project.

## 6. Executed validation and artifacts
Python 3.13.5: python research035.py, 4/4 tests passed in 0.020 s. 100 convolution checks and 100 hyperbola checks with formal additive integer weights (not real logarithms), 219 exact residual boundary identities (15 parameter/y combinations), positive rational discrete moment determinant and row-difference identity, five scope classifications. Git blob 0074ece518df7145a0d8096a7f566e7bfe0fe17d matched executed file and remote fetch. Graph 14 nodes checked in JS for unique IDs, missing dependencies, cycles, open dependencies. Label is human_proof_obstruction_pending_formal_review, not a formally certified rejection. No neural retraining or pipeline integration. Lean and Lake not installed; Research035.lean is an uncompiled algebraic fragment, not analytic verification; no formal axiom audit. No numerical finite test is used to prove a limit. Existing files preserved by new paths. No confidential information.

## 7. Sources and next
- Baez-Duarte integer dilation criterion https://arxiv.org/abs/math/0202141 ; discrete reduction in Research031.
- Johnston and Yang (2023), unconditional PNT error estimates for psi, theta, pi: https://doi.org/10.1016/j.jmaa.2023.127460 . Only arbitrary inverse-log decay is used, not RH-quality bounds.
- External report https://math.mit.edu/~drew/shortgrh/ checked 2026-12-07; last update 2026-11-27 17:27 UTC, reports external compact proof verification. Clay official page https://www.claymath.org/millennium/riemann-hypothesis/ lists Active. Neither external proof nor RH used as premise; no local external replication.
Next: derive fixed-degree summatory convolution estimates for j>=3 or use a different family that varies on the prime boundary and does not force the shifted polynomial to vanish. Prioritize an unconditional upper bound for unrestricted E, rather than adding only equivalent formulations. Investigate formalization of moment determinant and scoped search constraints before marking a candidate rejection certified.
