# 연구 044 — Ramanujan 좌표와 제곱인수 없는 정수 전체를 이용한 강화된 분산 필요조건

2026-12-16. 독립 RH 증명 **미완료**. 시작 HEAD a3607f73235a74d10013d41c67689001b9a1528c. 최근 커밋 8건, 연구043 문서·코드·그래프·Lean, 연구041 guard를 읽었다. README.md 조회는 404였다. 연구043의 소수 기반 필요조건을 제곱인수 없는 정수 전체로 확대한다. 기존 가중 최적 거리 상한을 갱신하지 않는다.

## 1. 정의
유한 실수 계수 c_k (2<=k<=L, 그 밖은 0), sum c_k/k=1,
r(n)=1-sum c_k (n mod k)/k, w_n=1/[n(n+1)], E=sum w_n r(n)^2.
V=Var_period(r), z_d=sum_{d|k} c_k/k (d>=2), J(d)=J_2(d).
연구042의 CRT와 약수 합 항등식으로 12V=sum J(d) z_d^2.
Z=zeta(2)<5/3. 절대수렴 오일러 곱으로 J(d)>=d^2/Z.
연구043의 정규화 논증 및 Báez-Duarte 기준은 최종 목표의 배경일 뿐, 아래 정리의 전제가 아니다.

## 2. Ramanujan 좌표의 정확한 표현
F_d(n)=sum_{k|d} mu(d/k)(n mod k), d>=2.
유한 Möbius 반전으로 n mod k=sum_{d|k} F_d(n) (F_1=0),
따라서 r(n)=1-sum_{d>=2} z_d F_d(n).
차분 (n mod k)-((n-1) mod k)=1-k*1_{k|n}.
sum_{k|d} mu(d/k)=0 이므로
F_d(n)-F_d(n-1)=-C_d(n),
C_d(n)=sum_{k|gcd(d,n)} k mu(d/k) 는 Ramanujan 합이다.
이는 가중 목적함수의 대각화를 주장하지 않는 정확한 유한 기저변환이다.

## 3. 모든 정수 계수의 GCD Gram 상계
c_k=k sum_{m>=1} mu(m)z_{km}. In the weighted Jordan inner product
a_k(d)=k mu(d/k)/J(d) if k|d, 0 otherwise, so c_k=<z,a_k>_J.
For k,l>=2,
|<a_k,a_l>_J| <= kl Z sum_{lcm(k,l)|d} 1/d^2
= Z^2 gcd(k,l)^2/(kl).
Absolute convergence follows from the same majorant; no assumption on cancellation.
For integer X>=2,
sum_{1<=k,l<=X} gcd(k,l)^2/(kl)
<= X sum_{a,b>=1} 1/(ab max(a,b)) <=5X.
Indeed write k=ga,l=gb, gcd(a,b)=1, count at most X/max(a,b) values of g, and drop coprimality. The infinite double series is 2 sum H_b/b^2-zeta(3).
H_b<=1+log b and the decreasing function (1+log t)/t^2 has integral 2 from 1 to infinity. Thus sum H_b/b^2<=3 and zeta(3)>=1.

Define Q_X=sum_{k=2}^X mu(k)^2, S_X=-sum_{k=2}^X mu(k)c_k.
Cauchy-Schwarz with the Gram majorant gives
S_X^2 <= 12 V Z^2 * 5X <= (500/3) V X.
This uses all squarefree indices, not only primes.

## 4. Weighted error controls the signed coefficient discrepancy
Normalization gives r(n)=1-n+sum c_k floor(n/k).
For d>=2, Delta r(d)=-1+sum_{k|d,k>=2} c_k.
Möbius inversion gives
c_k+mu(k)=sum_{d|k,d>=2} mu(k/d) Delta r(d).
Hence Q_X-S_X=sum_{d=2}^X Delta r(d) sum_{m<=X/d} mu(dm)mu(m).
The inner sum has absolute value at most X/d. By Cauchy-Schwarz,
(Q_X-S_X)^2 <= X^3 sum_{d=2}^X (Delta r(d)/d)^2.
The last sum is at most 5E_X, where E_X=sum_{n=1}^X w_n r(n)^2:
use (a-b)^2<=2a^2+2b^2; for d>=2, 2/d^2<=3w_d,
and 2/d^2<=2w_{d-1}. Thus
(Q_X-S_X)^2 <=5 X^3 E_X <=5 X^3 E.
Using Q_X^2 <= 2S_X^2+2(Q_X-S_X)^2 gives the simple rational polynomial:

    Q_X^2 <= (1000/3) V X + 10 E X^3.

The stronger version with E_X instead of E also holds. All inequalities are unconditional for finite normalized candidates.

## 5. Strengthened asymptotic necessary rate
The elementary squarefree identity mu(n)^2=sum_{d^2|n} mu(d) yields
Q_X = X/Z+O(sqrt(X)): expand the finite sum, replace floors with X/d^2 at error O(sqrt(X)), then bound the absolute series tail by O(X/sqrt(X)). No PNT or RH is used.
Thus Q_X/X -> 1/Z > 3/5.
Any finite normalized candidate has E>0 (choose a prime above L, whose residual jump is -1).
For a sequence E=e->0, take X=floor(9/(500e)), so eX->9/500.
Rearrange the polynomial:

    e V >= (3/1000)(eX)[(Q_X/X)^2-10eX].

Taking liminf yields

    liminf E V >= 243/25000000 = 0.00000972.

In particular V=Omega(1/E) along every such sequence. This improves research043's Omega(1/(E log^2(1/E))) in order, and does not require PNT. The constant is conservative, not asserted optimal. It excludes V=o(1/E) but does NOT show that allowing faster growth is sufficient; nor does it establish RH or a counterexample. The prior prime-based finite bound may still be sharper at small X.

## 6. Executed tests and verification limits
synthesis/research044.js: BigInt rational finite regression engine, Ramanujan basis and squarefree tradeoff, exact prefix examples. Executed actual JS function body: Ramanujan differences 3520; basis reconstruction 1800; jump inverses 4680; 240 grouped tradeoff certificates (each checks gcd budget, signed coefficient bound, difference norm, discrepancy, final inequality); exact prefix 5; invalid normalization rejection 1; exact rational asymptotic constant 243/25000000. Remote fetched source matched executed text (blob 1caf3ea18ea7638320ee6e7b1af8bf5afaf1b6f8). CLI reproduction: node synthesis/research044.js; CLI not executed this run.
At X=128 the exact prefix example has Q=77, V≈3.512024 and new finite bound V>=17787/128000≈0.13896094. Full infinite E not tested for these examples.
data/research044-dependencies.json: 21 nodes, 24 edges, duplicate/missing/cycle rejection 3, zero verified-premise eligibility. Five labeled candidate/failure examples. Neural retraining and integration not executed.
lean/Research044.lean: scalar tradeoff and rational constant drafts. Lean/Lake/Elan not found; github.com direct DNS lookup returned no addresses; Node v22.16.0 and PyTorch 2.10.0+cpu present. No Lean compile, axiom audit, CI, or independent peer review. No claims of literature priority. The mathematical proof relies on standard arithmetic, absolute series, Cauchy-Schwarz and classical analysis; no RH, GRH, external claim or prime independence. Draft status remains until formal/independent review.

## 7. References, status, and next research
Báez-Duarte https://arxiv.org/abs/math/0202141; NIST absolute Euler products https://dlmf.nist.gov/27.4 and divisor sums https://dlmf.nist.gov/27.6; squarefree counting https://mathworld.wolfram.com/Squarefree.html (the elementary proof is included above).
External status checked 2026-12-16: https://math.mit.edu/~drew/shortgrh/ reports verification of both external shorter editions, last updated 2026-11-27; https://www.claymath.org/news/millennium-prize-problems-update/ dated 2026-12-04 acknowledges the announcement and stresses rigorous human understanding and evaluation; https://www.claymath.org/millennium/riemann-hypothesis/ still lists Active. This project's independent proof has not replicated or relied on those external results.
Next: use the Ramanujan basis for the weighted kernel, with a scale-adaptive coefficient construction that allows V at least inverse error growth. Need an unconditional upper bound on the weighted distance tending to zero, not another claim that a necessary condition suffices. Modular rational solver, real-data neural training and Lean environment remain open. Existing files preserved; no credentials or third-party full texts added.
