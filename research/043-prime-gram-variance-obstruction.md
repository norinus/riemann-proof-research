# 연구 043 — 소수 계수의 rank-one Gram 항등식과 유계 주기분산의 보편적 장애

2026-12-15. 독립 RH 증명 **미완료**. 시작 main HEAD 54ba833e3f6372a9793668fdd493cd5bf9aaa388. 최근 커밋 8건, 연구042 문서·산술 코드·그래프·Lean 초안, 연구041 신경망 guard, 연구031 이산화 근거를 실제로 읽었다. 이번에는 Jordan 좌표를 사용하되 비가중 분산 자체를 최소화하지 않는다. 새 결과는 특정 최적해가 아닌 **모든 유한 정규화 계수 후보**에 적용되는 필요조건이다.

## 1. 정의와 기존 기반
L>=2, f_k(n)=(n mod k)/k, c_k=0 for k>L,
r(n)=1-sum_{k=2}^L c_k f_k(n), sum c_k/k=1 (r(1)=0).
E=sum_{n>=1} r(n)^2/[n(n+1)].
V=Var_period(r) over lcm(2,...,L), z_d=sum_{d|k,2<=k<=L} c_k/k for d>=2, zero extended.
J(d)=J_2(d)=d^2 prod_{p|d}(1-p^-2).
Research042 gives 12V=sum_{d>=2} J(d)z_d^2 and
c_k=k sum_{m>=1} mu(m)z_{km}.
This normalization does not reduce the limiting weighted approximation capability: for an arbitrary candidate with error E, replace r by r-2r(1)f_2, whose first point is zero and norm is at most (1+sqrt(2))sqrt(E), since |r(1)|<=sqrt(2E) and ||f_2||<=1/2. Research031 explains the equivalence of the unnormalized discrete approximation and the Baez-Duarte criterion (adding the k=1 fractional-part term to cancel the slope). The new inequalities themselves do not use RH or this equivalence.

## 2. Exact prime Gram formula
In the Hilbert space with inner product <u,v>_J=sum J(d)u_d v_d, define
a_p(d)=p mu(d/p)/J(d) when p|d and 0 otherwise.
Then c_p=<z,a_p>_J.
All inner products below converge absolutely: J(d)>=d^2/zeta(2). Write Z=zeta(2).
For p=q:
  <a_p,a_p>=p^2 sum_m mu(m)^2/J(pm)
             = Z(1+p^-2).
Indeed split squarefree m into those not containing p and those containing p once. The factor at p is p^2/(p^2-1) times (1+1/p^2); the remaining Euler product is Z(1-p^-2).
For distinct primes p,q:
  <a_p,a_q>=pq sum_{d: pq|d} mu(d/p)mu(d/q)/J(d)
             = Z/(pq).
Both Moebius factors are nonzero only at d=pq*m, with m squarefree and coprime to pq, and their product is mu(m)^2. The Euler product omitting p,q gives the displayed value. These evaluations use only absolutely convergent series.

For any finite set of primes P, put u_p=1/p. Then
    G = Z (I+u u^T).
In particular for arbitrary real b,
    |sum b_p c_p|^2 <= 12 V Z (sum b_p^2 + (sum b_p/p)^2).
Choosing b=c and applying Cauchy-Schwarz to c·u gives
    sum c_p^2 <= 12 Z(1+sum p^-2) V <= 12 Z^2 V.
The zero-vector case is trivial. Since Z<sum_{n<=5} 1/n^2+1/5=5989/3600<5/3,
    sum c_p^2 <= (100/3)V.
No prime-density bound is needed so far.

Sharper rational certificate: set b=c-u(c·u)/(1+u·u). Then (I+uu^T)b=c and
    Q=c·b=||b||^2+(u·b)^2 >=0.
The same inequality gives Q^2 <=12 V Z Q, hence
    V >= [sum c_p^2 - (sum c_p/p)^2/(1+sum p^-2)]/20.
If Q=0 the conclusion is immediate. This uses the exact rank-one inverse, not a numerical matrix inversion.

## 3. Weighted error controls prime coefficients
Let P consist of all odd primes <=X (X an integer >=2), q=|P|=pi(X)-1. From r(n)=1-n+sum c_k floor(n/k) we get
    r(p)-r(p-1)=c_p-1.
For real x,y and p>1, direct expansion gives
    2p[(p+1)x^2+(p-1)y^2]-(p^2-1)(x-y)^2
      =((p+1)x+(p-1)y)^2.
Divide by 2p^2(p^2-1)>0:
    w_(p-1)x^2+w_p y^2 >= (x-y)^2/(2p^2).
The pairs (p-1,p) for odd primes are disjoint. Thus
    E >= sum_{p in P} (c_p-1)^2/(2p^2),
    sum_{p in P}(c_p-1)^2 <= 2X^2 E.
These statements include primes p>L with c_p=0. Combining 1=(c_p-(c_p-1))^2<=2c_p^2+2(c_p-1)^2 with the Bessel bound yields the key elementary tradeoff:
    pi(X)-1 <= (200/3)V + 4 X^2 E.
Also by the Euclidean triangle inequality,
    sqrt(q) <= sqrt((100/3)V)+X sqrt(2E).

## 4. General obstruction and necessary rate
For ANY normalized finite-candidate sequence with E->0, fixing X first and taking liminf gives liminf V >= 3q/200 (or 3q/100 by the sharper triangle bound). Euclid's theorem q->infty then implies
    E->0 => V->infty.
Equivalently, any fixed variance cap V<=B yields a uniform strictly positive lower bound
    E >= max(0, [pi(X)-1-(200/3)B]/[4X^2])
for every X>=2. Choose X large enough to make the numerator positive. This is independent of support size L. Example B=1/5 and X=97: q=24, E>=8/28227>0. It excludes all bounded-variance approximate optimizers, including any sequence with bounded periodic mean square A=V+mean^2. It does NOT exclude unbounded-variance candidates; it is not an RH counterexample.

Optional stronger necessary growth corollary using the classical prime number theorem, not RH: for a normalized finite-candidate sequence with E=e->0, e>0 (a prime above L gives a nonzero pair contribution), let ell=log(1/e), X=floor(1/(8e ell)). Then X->infty, log X~ell, pi(X)-1~1/(8e ell^2), and 4X^2 e~1/(16e ell^2). Substituting into the tradeoff gives
    liminf e V [log(1/e)]^2 >= 3/3200.
This is an analytic necessary rate, not a numerical fit or sufficient criterion. No new upper bound on optimal weighted distance is established.

## 5. Implementation and executed regression checks
synthesis/research043.js: standalone exact BigInt rational arithmetic, finite Euler-product Gram enumeration, rank-one and cap lower certificates, normalization rejection. The actual function body ran before commit; remote content was fetched by resulting commit and matched the executed source text exactly (blob 8730f4b88baac1c54590d2f5f448734a25b812b0). No claim of remote function replay or Node CLI execution. Reproduction: node synthesis/research043.js.
Actual counts: finite Euler Gram 203; coefficient bounds 680; prime jumps 2125; weighted pairs 2125; combined tradeoff 340; cap checks 340; invalid normalization rejected 1; finite interpolation 6. Also exact zeta bound 5989/3600 and cap example 8/28227 checked. Finite enumeration does not prove infinite identities.
Interpolation examples set c_k=-mu(k) for 2<=k<=K and use c_(K+1) to enforce normalization. Their first K residuals vanish by sum_{k<=n} mu(k) floor(n/k)=1; exact tests confirmed this for K=8,16,32,64,128,256. At K=256, 53 odd primes; V>=2.558409857302 (display truncation only), actual exact rational V displayed 7.223749792662. No claim that full E of these examples converges to zero. No improvement claimed over the previous best weighted-error bound.
data/research043-dependencies.json: graph 23 nodes, 22 edges, checked duplicate/cycle/missing rejection and no verified-premise eligibility; draft, reference, finite_test, open distinct; six training labels, including bounded-variance route exclusion, necessary-not-sufficient rate, and prefix-only failure. No neural retraining or integration into the existing ranker executed this run.
lean/Research043.lean: three algebraic lemma drafts with print axioms; Lean/Lake/Elan unavailable in local environment, github.com DNS lookup returned no addresses; Node v22.16.0 present. Lean compilation, full formal proof, formal axiom audit and CI were not executed. No RH, GRH, external proof, probabilistic independence or unproved prime distribution assumed. Classical real analysis, arithmetic and PNT (optional rate only) are explicit dependencies. Independent peer review and literature priority remain unestablished.

## 6. Sources and next steps
Báez-Duarte original https://arxiv.org/abs/math/0202141; NIST https://dlmf.nist.gov/27.2 (PNT and Jordan), https://dlmf.nist.gov/27.4 (absolute Euler products), https://dlmf.nist.gov/27.6 (divisor sums). External status checked 2026-12-15: https://math.mit.edu/~drew/shortgrh/ last updated 2026-11-27 17:27 UTC reports kernel, axiom and external verifier checks of separate compact/readable Lean proofs; an additional readable run on smaller hardware stopped without verdict. https://www.claymath.org/millennium/riemann-hypothesis/ remains Active. No independent replication of external proof by this project and no reliance on it.
Next research: retain the weighted objective E; exploit Jordan basis only as computational preconditioner, not uniform regularization cap. Explore weighted kernel via Ramanujan-sum differences, and construct coefficients allowing V to diverge while E->0. Need rigorous upper bound on d_N^2 independent of RH; a lower bound on V cannot supply that. Exact modular solver and verified Lean environment remain open. Existing files from earlier runs are preserved; original research code and bibliographic links only, no secrets.
