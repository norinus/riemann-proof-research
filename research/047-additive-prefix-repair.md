# 연구 047 — 덧셈 보정의 정확한 prefix 복원과 안정성

2026-12-19. 독립 RH 증명 미완료. 시작 HEAD 842ec2a686bb9218ee752a734e1e1bebfd8f4e48. 최근 커밋 6개, 연구046 코드·기록·그래프, neural/research041_guard.py 확인.

## 정리: prefix 복원과 가중 오차 제어
유한 실수 계수 q(1)=1, sum q(k)/k=0. A_q(n)=sum q(k)floor(n/k), r=1-A_q, E=sum r(n)^2/[n(n+1)]. K>=2. E_K=sum_{n<=K} w_n r(n)^2, T=E-E_K. r(1)=0.
d_r(n)=r(n)-r(n-1) (n>=2).
p(1)=0; p(k)=sum_{d|k,d>=2} mu(k/d)d_r(d) (2<=k<=K); p(K+1)=-(K+1)sum_{k=2}^K p(k)/k; zero otherwise.
Then q'=q+p, Q'(1)=0, q'(1)=1, A_p(n)=r(n) on 1..K by finite Mobius inversion. Therefore r'=0 and q'(n)=mu(n) there. This additive repair need not preserve any fixed factor.

Put S=sum_{k=2}^K |p(k)|/k. Using divisor counting, S<=sum_{d=2}^K |d_r(d)| H_floor(K/d)/d. By Cauchy, S^2<= (sum d_r(d)^2/d^2)(sum H_floor(K/d)^2).
First factor <=5 E_K: (a-b)^2<=2a^2+2b^2, r(1)=0; the coefficient for r(n)^2 divided by w_n is at most 2[(n+1)/n+n/(n+1)]<=5 for n>=2.
Second factor <=5K: H_m<=1+log m and sum_{d=1}^K (1+log(K/d))^2 <= integral_0^K (1+log(K/x))^2 dx=5K, by monotonicity; integrable endpoint at zero.
Hence S^2<=25 K E_K.
For n>K, A_p(n)=sum_{k=2}^K p(k)[floor(n/k)-(K+1)/k floor(n/(K+1))]. Cancellation of linear parts implies absolute value <=(K+1)S, since each bracket is difference of two nonnegative fractional parts with magnitudes <=(K+1)/k. Tail weight sum=1/(K+1).
Consequently ||A_p||_tail^2<=25 K(K+1)E_K, and by triangle inequality:
  sqrt(E') <= sqrt(T)+5 sqrt(K(K+1) E_K).
  E' <= (1+5(K+1))^2 E.
This transfers an already converging approximation to exact prefixes, even increasing K with K^2 E->0 (e.g. K=floor(E^(-1/3)) eventually). Does not establish E->0.

## Connection to RH
Báez-Duarte integer criterion in L2(0,infinity), reciprocal variable y, approximates indicator y>1 by finite combinations of fractional parts {y/k} in measure dy/y^2. On 0<y<1 the error norm squared equals the square of coefficient slope sum c(k)/k. Thus this slope tends to zero and can be removed by subtracting it times {y} (finite norm). With q=-c after normalization, A_q=-sum q(k){y/k}. On [1,2) A_q=q(1) so q(1)->1. Correct it by adding (1-q(1))(delta_1-2delta_2), a fixed finite-norm normalized direction; convergence preserved. Conversely normalized approximations have zero error on (0,1). Thus zero distance in normalized q(1)=1 family iff RH by the cited criterion. The repair shows zero distance with any fixed exact prefix K iff unrestricted zero distance. No circular use of RH in the repair.

## Exact test and failure
For seed q=(1,-1,-1,-2/3) from research046, r(4)=2/3. Direction delta_4-(5/4)delta_5 has normalization zero, vanishes on n<4, equals 1 at n=4. Adding (2/3) times this direction extends prefix 3 to 4, with strict energy reduction certified by exact intervals. However take the seed plus (-1/2)(delta_4-(5/4)delta_5) plus (-2)(delta_5-(6/5)delta_6). It also has prefix 3, r(4)=7/6; forced extension by 7/6 increases energy strictly. Thus forcing exact next residual zero is not a globally monotone algorithm. Test intervals use 8192 terms, 72-bit outward rounding and tail bound (1+sum_{k>=2}|q(k)|)^2/8193.
Results: {"harmonic":63,"repairs":96,"prefixChecks":832,"tailChecks":2304,"rejected":3,"better":{"coefficient":"2/3","before":{"lo":"319160342900215685835/4722366482869645213696","hi":"81727397876440699887/1180591620717411303424","loDecimal":0.0675848314733657,"hiDecimal":0.06922579869470641},"after":{"lo":"194396414984949979973/4722366482869645213696","hi":"202866151580682259601/4722366482869645213696","loDecimal":0.041165042080093056,"hiDecimal":0.04295857856788073}},"worse":{"coefficient":"7/6","before":{"lo":"613462301035683759373/2361183241434822606848","hi":"1263277584131260775591/4722366482869645213696","loDecimal":0.25981139043783,"hiDecimal":0.2675094338217485},"after":{"lo":"1335280427318678736457/4722366482869645213696","hi":"1374352651134862502705/4722366482869645213696","loDecimal":0.2827566289406805,"hiDecimal":0.291030494164381}}}
JS function body actually executed; Node CLI not executed in this run. Lean/Lake/Elan not found in local environment; Lean draft not compiled. No neural retraining; graph and four labeled examples added, eligible verified premises empty. Human derivation draft, independent review and novelty not established. No external AI proof used.
Sources: https://arxiv.org/abs/math/0202141 ; https://math.mit.edu/~drew/alpoge-anon-claude/index.html (2026-12-16 verification report, external only); https://www.claymath.org/news/millennium-prize-problems-update/ (2026-12-04); https://www.claymath.org/millennium/riemann-hypothesis/ (Active, checked 2026-12-19).
Next: optimize in the kernel of prefix evaluation, use certified descent intervals, seek a uniform global convergence estimate rather than prefix growth alone. Formalize Mobius inversion and tail estimate, not merely scalar algebra.
