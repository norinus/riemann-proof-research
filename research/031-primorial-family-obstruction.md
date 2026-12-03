# 연구 031 — 소수곱(primorial) 계수군 전체의 실패 증명
2026-12-03. 독립 RH 증명 미완료. 시작 HEAD 0b8694c334e9c80b3b6a3956d2110c012bdec93a; 최근 커밋 8건, 연구030 문서와 Python, 인간용 공식 목표, 연구029 신경망 학습 코드를 확인. 기존 파일 보존.

## 1. 제한된 후보군
정수 y>=3, Q=prod_{p<=y} p, Phi=prod_{p<=y}(p-1), delta=Phi/Q. f_k(n)=(n mod k)/k, r(n)=1-sum_{k>=2}c_k f_k(n), E=sum_{n>=1}r(n)^2/[n(n+1)].
후보군 F_y: 모든 1<d|Q 에 c_d=-a mu(d), 그 외 0으로 시작하되 k>=Q 에 임의의 유한 개수의 실수 보정 b_k를 추가할 수 있다 (Q 자체 중복 허용). a 또한 임의의 실수. Q보다 작은 약수 계수의 공통 스케일을 유지하는 제한된 가족이며 모든 제곱인수 없는 계수군을 뜻하지 않는다.
C_Q(n)=sum_{d|Q}mu(d) floor(n/d)=#{1<=m<=n:gcd(m,Q)=1} by inclusion-exclusion. Since f_1(n)=0, for 1<=n<Q,
    r(n)=1-a C_Q(n)+t n,  t=a delta-sum_{k>=Q}b_k/k.
Q>y: a prime factor of Q-1 is greater than y, since gcd(Q-1,Q)=1 and Q>=6. Hence C_Q(n)=1 for 1<=n<=y.

## 2. 두 유한 블록으로 얻는 보편적 이차 부등식
w_n=1/[n(n+1)], S=sum_{n<=y}w_n=y/(y+1), H=sum_{n<=y}n w_n=sum_{n<=y}1/(n+1), T=sum_{n<=y}n^2 w_n=y-H, V=T-H^2/S>0 (weighted variance; at least two distinct n).
Complete the square:
    E >= sum_{n<=y} w_n (1-a+tn)^2
      = S(1-a+tH/S)^2 + V t^2 >= V t^2.
Since H=O(log y), V~y.
On Q/2<=n<Q, C_Q(n)>=Phi/2: reflection m -> Q-m pairs reduced residues, no fixed reduced residue at Q/2 for Q>=6. On that block sum w_n=1/Q and sum n^2 w_n<=Q. Using (x+y+z)^2<=3(x^2+y^2+z^2) on a C_Q(n)=1+tn-r(n) and summing,
    a^2 Phi^2/(4Q) <= 3(1/Q+Q t^2+E).
Consequently
    a^2 Phi^2 <= 12(1+Q E+Q^2 E/V).
These are finite-sum inequalities valid unconditionally for the full E. No need for disjoint blocks: each is bounded by E separately.

## 3. Elementary density bound, no PNT or RH
J=ceil(y/6). All primes p>=5 are among 6j-1 or 6j+1 for 1<=j<=J. Because each factor is in (0,1), and log(1-1/k)>=-1/(k-1),
    log(delta) >= -log 3 - sum_{j<=J}(1/(6j-2)+1/(6j))
               >= -log 3 - (5/12) H_J.
Here H_J=sum_{j<=J}1/j<=1+log J. Since e<3, delta^12 J^5 >= 3^(-17). Thus delta sqrt(y) -> infinity; also Q>=y and V~y. This weaker-than-Mertens bound is sufficient.

## 4. Main theorem: even the best candidate fails
    lim_{y->infinity} inf_{c in F_y} E(c) = 1.
Proof: zero coefficients are allowed, giving E=1. Uniformly among candidates E<=1, the two inequalities give |t|<=1/sqrt(V) -> 0 and
    a^2 <= (12/delta^2)(1/Q^2+1/Q+1/V) -> 0.
Indeed the RHS is O(y^(-1/6)) from the elementary density bound. For any fixed K, y>=K, r(n)=1-a+tn tends uniformly to 1 over 1<=n<=K. Hence liminf of the infimum over E<=1 is >= sum_{n<=K}w_n=K/(K+1). Send K->infinity. Candidates with E>1 cannot improve the infimum. This is an analytic obstruction, not a numerical conjecture. It rejects a broad restricted family even with arbitrary high-modulus corrections; not RH, not an obstruction to general nonuniform coefficients.

## 5. Explicit exact-prefix divergence
Set a=1, b_Q=Phi, no other corrections. Then t=0; r(n)=0 for all n<=y. Yet on the upper half block r(n)=1-C_Q(n), so
    Q E >= (Phi/2-1)^2.
Since Phi^2/Q=Q delta^2->infinity and Phi->infinity, E->infinity. This gives a canonical failure tied to the multiplicative construction, beyond the arbitrary spikes of Research030. Exact rational lower bounds: y=5 Q=30 Phi=8 E>=3/10; y=7 Q=210 Phi=48 E>=529/210; y=11 Q=2310 Phi=480 E>=57121/2310; y=19 Q=9699690 Phi=1658880 E>=52920696517/746130. Only lower bounds, not full energies.

## 6. Audit of the discrete criterion
Source: Baez-Duarte, https://arxiv.org/abs/math/0202141. Integer dilations rho(1/(kx)) approximate chi_(0,1) in L2(0,infinity) iff RH. For discrete residues define s=sum_{k>=2}c_k/k; adding c_1=-s cancels the fractional slope. For x=1/(n+u), n>=1, 0<=u<1, each rho((n+u)/k)=f_k(n)+u/k, including k=1 with f_1=0. Hence corrected continuous residual equals r(n) and for x>1 it vanishes, yielding exactly E. Conversely for any finite continuous coefficients the residual on each cell is r(n)-u*sum c_k/k. The inequality integral_0^1 (r-u v)^2 du>=r^2/4 and dx=du/(n+u)^2 (absolute measure) imply the continuous error squared >= E/8 (since w_n<=2/(n+1)^2). Thus the discrete formulation with no k=1 term is equivalent in the limit; not a new proof. The equivalence is not used to establish the failure inequalities.

## 7. Executed tests and dependencies
Python 3.13.5, python synthesis/research031.py: 5/5 groups passed, 0.113 s. Exact Fraction checks: 243 divisor-formula points (y=3,5,7); 15 square completions; 12 two-block cases; 98 elementary density cases; 4 corrected-prefix failure cases. Git blob ca52b1ada92a1de804179006316893b1901f68e6 matched remote after code commit da3c7044e915c8327ea73cf2b86e4db30849f336. Dependency graph 13 nodes checked for duplicate IDs, missing/forward dependencies, and direct open-premise leakage; remote text matched. Two negative search labels. Neural retraining not performed; these labels should act as hard exclusions before neural ranking, since earlier holdout performance failed. Lean/lake not found; two algebraic lemma drafts in lean/Research031.lean, print axioms included, no compile or formal axiom audit claimed. Human derivations use standard real algebra, inclusion-exclusion, logarithm/harmonic bounds and finite sums. No RH or external proof assumed. Literature priority not established. Finite tests do not prove the asymptotic theorem.

## 8. Sources and next
Baez-Duarte (2002) above; Mobius inversion https://dlmf.nist.gov/27.5 ; Mertens product context (not needed in proof) https://arxiv.org/abs/2002.03361. External official MIT verification report https://math.mit.edu/~drew/shortgrh/ checked 2026-12-03, page updated 2026-11-27 17:27 UTC; CMI https://www.claymath.org/millennium/riemann-hypothesis/ still Active. MIT reports compact external proof checks; no independent replay by this project, no use as premise.
Next: nonuniform coefficients depending on divisor size within Q, with explicit prefix/tail energy control; use omission certificates and current hard family exclusions, avoid treating an RH-equivalent bound as proof. Full independent proof remains open in this project.
