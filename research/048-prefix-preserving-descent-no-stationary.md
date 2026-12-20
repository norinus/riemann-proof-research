# 연구 048 — 고정 prefix를 보존하는 엄밀한 감소와 유한 정류점의 부재

2026-12-20. 독립 RH 증명 미완료. 시작 HEAD 555f0f7003aaeae5a8e2bfd27df4abe821f939f9. 최근 커밋 6개, 연구047 기록/코드/그래프/Lean, neural/research041_guard.py 및 verification/lean039 버전 설정을 조회했다. 기존 파일은 수정하지 않는다.

## 1. 정의
q: 유한 지지 실수 계수, q(1)=1, sum q(k)/k=0.
A_q(n)=sum q(k)floor(n/k), r(n)=1-A_q(n).
w_n=1/[n(n+1)], E=sum w_n r(n)^2.
r은 P=lcm(support(q)) 주기이고 r(P)=1, r(1)=0. 따라서 bounded이며 E>0.
고정 K>=1에서 모든 m>K에 대해 p_m=m delta_m-(m+1)delta_(m+1).
A_p_m(n)=D_m(n)=(n mod (m+1))-(n mod m). D_m(n)=0 for n<m, |D_m|<=m.
q+t p_m은 정규화와 1..K 잔차를 보존한다.
임의의 유한 p supported on k>K, sum p(k)/k=0은 이러한 p_m의 유한 선형결합이다: coefficient u_m=sum_(K<k<=m) p(k)/k, p(k)=k(u_k-u_(k-1)), u_m eventually 0.

## 2. 무조건적인 유한 정류점 부재 (human derivation; not Lean-verified)
Claim: for every admissible finite q and every K, some m>K has B_m=<r,D_m>_w nonzero.
Define F(m)=sum_(n>=1) r(n)(n mod m)w_n. It converges absolutely for each fixed m. B_m=F(m+1)-F(m).
Assume all such B_m vanish; then F(m) constant for m>=K+1.
Let a be the mean of periodic r. Its partial sums are a*n+O(1). Split F(m) at n=m:
F(m)=sum_(n<m) r(n)/(n+1) + O(1) since |n mod m|<=m and sum_(n>=m) w_n=1/m. By summation by parts the first term is a log m+O(1). Constancy forces a=0.
Now partial sums A(n)=sum_(j<=n)r(j)=O(1). Set S(t)=sum_(n>=t) w_n r(n). Abel summation gives S(t)=O(t^-2), and L=sum_(n>=1) r(n)/(n+1) converges by Dirichlet's test.
Exact identity: F(m)=L-m sum_(j>=1) S(jm). To justify it, truncate n<=N, write floor(n/m)=sum_(j<=N/m) 1_(n>=jm); the difference between the truncated tail sums and S(jm) totals floor(N/m)*S(N+1), which tends to zero. The series over j converges absolutely.
Hence F(m)->L. Constancy implies H(m):=sum_(j>=1)S(jm)=0 for all m>=K+1.
Möbius inversion over multiples:
S(m)=sum_(k>=1) mu(k) H(km).
The rearrangement is justified by sum_(k,j>=1)|S(kjm)|<=C m^-2 zeta(2)^2. The divisor sum of mu is 1 at 1 and 0 elsewhere.
Therefore S(m)=0 for m>=K+1, and w_m r(m)=S(m)-S(m+1)=0 there. Periodicity contradicts r(P)=1 (take any sufficiently large multiple of P). This proves the claim.

Consequently some t yields strict decrease E(q+t p_m)<E(q) preserving any prescribed finite prefix, even if that prefix is not exactly zero. In particular an exact prefix stays exact. This excludes finite stationary candidates, not nonzero infinite-dimensional minimizing residuals.

## 3. Generalization and the missing estimate
Let arbitrary r in the weighted Hilbert space be orthogonal to all D_m for m>K. If its unweighted partial sums A(n)=O(n^theta) for some 0<=theta<1, summation by parts yields S(t)=O(t^(theta-2)) and convergence of L. The same truncated identity holds: floor(N/m) S(N+1)=O(N^(theta-1)) tends to zero, F(m)-L=O(m^(theta-1)). Absolute double sum is bounded by C m^(theta-2) zeta(2-theta)^2. Thus r(n)=0 for n>K. This argument does not require periodicity. If r also has exact zero prefix then r=0.
For K=1 the orthogonal projection residual r_* of the normalized affine family (closed in the weighted Hilbert space) has r_*(1)=0 by continuity of coordinate evaluation, and is orthogonal to all D_m, m>=2. Thus the estimate A_*(n)=O(n^(1-epsilon)) would suffice to obtain zero distance and hence RH using the normalized Baez-Duarte criterion (research047). The estimate is OPEN; no inference from periodic finite candidates to their Hilbert limit is allowed. The existence of a strictly improving direction at each finite candidate is not a uniform contraction. For fixed r and m>K, B_m^2/||D_m||^2 <= sum_(n>K) w_n r(n)^2 by Cauchy; this upper bound tends to zero as K grows with r fixed. It is not an obstruction for all exact-prefix families with varying r. A positive decreasing sequence 1+2^-j illustrates why descent alone does not imply zero limit.

## 4. Exact descent certificate and tests
E'=E-2tB+t^2 D with D=||D_m||^2>0. Bound B in [lo,hi] and D<=U by signed outward rounding on scale 2^64 for n<=32768. Let b=lo if lo>0, hi if hi<0, otherwise 0. Choose t=b/U when b nonzero. Then tB>=tb and t^2D<=t^2U=tb, hence E'<=E-b^2/U. Works for either sign of B. For a zero-containing interval the status is inconclusive, not no descent.
Tail bound for B is R*m/(N+1) and for D is m^2/(N+1), where R=1+sum |q(k)| bounds |r|. Fractions and rounding use BigInt; no floating-point decisions in certificates.
Actually executed JS function and replayed remote code (blob 8daafd7621ba507987ba90ee11a12caeeb2444dc). 40 candidate directions, 38 certified, 2 inconclusive. 640 exact point identities, 26 prefix checks, 5 interval-overlap crosschecks (N=65536, 80 bits), 5 invalid-input/graph rejections. These are not infinite theorem proofs.
Case / frozen K / selected m / guaranteed energy decrease (decimal display):
positive mean q=(1,-2): 1 / 2 / 0.20992860040665753
zero mean q=(1,0,-3): 2 / 3 / 0.138267269327
exact prefix 3 q=(1,-1,-1,-2/3): 3 / 4 / 0.02745195798829774
exact prefix 4 q=(1,-1,-1,0,-5/6): 4 / 6 / 0.013671393796392671
frozen prefix 16 q=(1,0,-3): 16 / 17 / 0.0024394233016284865 (prefix values preserved, NOT zero).
All rational certificates and 40 examples in data/research048-dependencies.json.
Graph audited, no eligible verified premises; draft/reference/finite_test/open are distinct.

## 5. Neural ranking prototype
neural/research048_rank.js trains a 6-input/8-hidden tanh MLP using JS SGD, predicting log10 of certified decrease lower bounds. Seed-disjoint split by exact q: 24 certified training rows, 16 held-out rows (same held-out q at two K), no inconclusive row treated as negative. 160 epochs actually executed. Training MSE 8.202230912630723 -> 0.640316317116105. Held-out top picks m=3,17, equal to ascending-m baseline. No demonstrated ranking improvement or generalization; only a smoke test on four distinct q overall. Gate rejects inconclusive stored records but does not independently authenticate stored certificate data; fresh exact certificate computation is mandatory before any update. Existing PyTorch theorem ranker unchanged. No proof premise approved by the model.

## 6. Verification and sources
Direct proof, summation by parts, absolute convergence, Möbius inversion and contradiction used; exact integer tests independently check pointwise update and certificate intervals. Full infinite proof not formalized or independently peer reviewed. Lean scalar draft only: lean/lake/elan not found locally; Node v22.16.0 and Python 3.13.5 available. JS function execution, not Node CLI; no CI or formal axiom audit performed. No RH or external AI theorem used as assumption. Novelty not established.
Sources: https://arxiv.org/abs/math/0202141 (integer criterion); https://math.mit.edu/~drew/alpoge-anon-claude/index.html (external checks, last updated 2026-12-16; semantic statement matching remains separate); https://www.claymath.org/news/millennium-prize-problems-update/ (2026-12-04); https://www.claymath.org/millennium/riemann-hypothesis/ (Active checked 2026-12-20). No external result counted as independent proof.
Next: derive unconditional constraints on the projected residual partial sums or another sufficient regularity for the multiple inversion, and formalize the full summability argument. Do not confuse finite descent or training loss with RH.
