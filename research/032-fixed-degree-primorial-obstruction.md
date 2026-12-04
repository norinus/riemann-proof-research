# 연구 032 — 고정 차수 다항식 소수곱 계수군 전체의 실패
2026-12-04. 독립 RH 증명 미완료. 시작 HEAD 213c7de35e1a1877ece90d063a2e94ed8c93fdff; 최근 커밋 8건, 연구031 문서/코드/그래프, 연구029 신경망 및 인간 중심 공식 목표를 읽었다.

## 1. 정리와 적용 범위
Fix an integer m>=0 independently of y. Q=prod_{p<=y}p, phi=phi(Q), delta=phi/Q, tau=2^pi(y). Let P_y(X)=sum_{j=0}^m a_j X^j with arbitrary real coefficients (allowed to grow without bound). Base coefficients c_d=-mu(d)P_y(d/Q) for 1<d|Q, zero elsewhere; add arbitrary finite real corrections b_k at k>=Q, including Q. Set f_k(n)=(n mod k)/k, r(n)=1-sum total coefficients*f_k(n), E=sum_{n>=1}r(n)^2/[n(n+1)].
Claim: lim_{y->infty} inf E over this family = 1. Unlike Research031, nonconstant weights of any fixed finite degree are admitted; no bounded-coefficient assumption. This rejects only the specified family, not RH or all polynomial approaches.

## 2. Extracting a single coefficient by finite Fourier cancellation
For 0<=n<Q, corrections contribute -Bn, B=sum b_k/k. In this block r(0)=1. Define z_l=exp(-2pi i l/Q), R_l=(1/Q)sum_{n=0}^{Q-1}r(n)z_l^n, 1<=l<Q.
For d|Q, partition into blocks of length d. If z_l^d!=1 the geometric sum over blocks vanishes; otherwise sum_{j=0}^{d-1} j z_l^j=-d/(1-z_l). Thus the normalized transform of f_d is -1/[d(1-z_l)] if Q/d divides l, else zero. The normalized transform of n is -1/(1-z_l). It follows that
    (1-z_l) R_l = B + sum_{1<d|Q, Q/d|l} c_d/d.
For a prime p|Q with Q/p>1, subtract l=1 from l=p:
    c_{Q/p}/(Q/p) = (1-z_p) R_p - (1-z_1) R_1.
Cauchy-Schwarz and n(n+1)<=Q^2 for n<Q give |R_l|^2<=Q E+1/Q. Also |1-z_l|<=2pi l/Q. Therefore
    |c_{Q/p}| <= 2pi(1+1/p) sqrt(Q E+1/Q) <= 3pi sqrt(Q E+1/Q).
In particular c_{Q/p}^2 <= 100(Q E+1/Q). This bound does not depend on the arbitrary high corrections or polynomial coefficients.

## 3. Interpolation bounds all polynomial coefficients
Fix m+1 distinct primes p_i once and for all; for large y each divides Q and Q/p_i>1. Since Q is squarefree, |c_{Q/p_i}|=|P_y(1/p_i)|. The evaluation matrix (p_i^(-j)) is a fixed invertible Vandermonde matrix. Its inverse has finite norm depending only on the chosen primes and m. Hence for E<=1, sum_{j=0}^m |a_j|=O_m(sqrt Q), uniformly over the candidate family. Write A=sum_{j>=1}|a_j| and h(X)=P_y(X)-a_0.
For 0<=n<Q the inclusion-exclusion identity from Research031 gives
    r(n)=1-a_0 C_Q(n)+tn+eta(n),
    t=a_0 delta-B, C_Q(n)=#{1<=k<=n:gcd(k,Q)=1},
    eta(n)=sum_{1<d|Q} mu(d) h(d/Q) f_d(n).
Since |h(d/Q)|<=A d/Q and 0<=f_d(n)<=min(1,n/d), we obtain
    |eta(n)|<= A tau min(1,n/Q).
All constants uniform for fixed m. For any eps>0, tau=O_eps(Q^eps) and delta^(-1)=O_eps(Q^eps): for sufficiently large primes 2<=p^eps and (1-1/p)^(-1)<=p^eps, with finitely many small-prime factors absorbed in constants. Also delta sqrt(y)->infty by the elementary Research031 bound delta^12 ceil(y/6)^5>=3^-17. Q>y as established there.

## 4. Two-block energy forces the constant term to vanish
On 1<=n<=y, C_Q(n)=1. For weights w_n=1/[n(n+1)], define S=sum w_n, H=sum n w_n, T=sum n^2 w_n, V=T-H^2/S~y as in Research031. Completing the square and applying the triangle inequality in the weighted finite norm gives
    |t| sqrt V <= ||r-eta|| <= sqrt E + A tau sqrt T/Q.
Uniformly for E<=1 this gives |t|=O(y^(-1/2)+A tau/Q).
On the block Q/2<=n<Q, C_Q(n)>=phi/2, sum w_n=1/Q and sum n^2 w_n<=Q. Applying the triangle inequality to a_0 C_Q=1+tn+eta-r yields
    |a_0| <= 2(1+Q|t|+A tau+sqrt(Q E))/phi.
Take eps=1/8. Because A=O_m(sqrt Q), A tau/Q=O_m(Q^(-3/8)), and delta^(-1)=O(Q^(1/8)), the contribution of perturbations divided by delta is O_m(Q^(-1/4)). The term y^(-1/2)/delta tends to zero by the elementary density bound. The remaining terms also vanish. Thus a_0->0 and t->0 uniformly under E<=1. For each fixed n, eta(n)->0 and r(n)->1.
Zero coefficients give E=1, so candidates with E>1 cannot improve the infimum. For each fixed K, uniform convergence on 1<=n<=K gives liminf inf E >= sum_{n<=K}w_n=K/(K+1). Send K->infty. This proves the stated obstruction by ordinary finite Fourier algebra, interpolation, real inequalities and elementary limits; no RH premise.

## 5. Tests, audits, limitations
Executed Python 3.13.5, SymPy 1.14.0: python synthesis/research032.py, 4/4 test groups passed in 0.368 s. Exact rational/cyclotomic reductions: 2 base projections and 7 prime-frequency extractions; 7 coefficient bound checks; 210 perturbation points with two bounds each; one exact interpolation. No floating-point Fourier evidence used. Tested file blob acb4eb3b1c8c0f51a11dc7bffc368bd6650fcfd5 matched remote after code commit 87b7a812338e944f417962fc3b6c144d1c4f6c5b. Graph 12 nodes: unique IDs, topological dependencies, direct open-premise exclusion checked; one negative search label, not integrated into ranker. No neural retraining this run. Lean/lake absent locally; two finite square inequality drafts only, no compile or axiom audit. Finite tests do not prove infinite theorem; human argument above is separate and not independently peer reviewed. Literature priority unknown. No external RH proof premise.

## 6. Sources and next
Baez-Duarte (2002), https://arxiv.org/abs/math/0202141, integer dilation criterion, with discrete reduction in Research031. Research031 density and weighted completion are used explicitly; Fourier identity derived here from finite geometric sums. MIT official external report https://math.mit.edu/~drew/shortgrh/ checked 2026-12-04, last updated 2026-11-27 17:27 UTC; compact external proof formal checks reported, not replayed here. CMI https://www.claymath.org/millennium/riemann-hypothesis/ still Active. Next: investigate families with growing degree, or a different basis (e.g. logarithmic weights), and seek unconditional upper bound for full weighted E. Fixed-degree exclusion is not applicable to growing degree, arbitrary weights or arbitrary modulus support below Q. Inverse Vandermonde norm depends on m; cannot extend the proof to m(y) without quantitative analysis. Full independent proof remains incomplete.
