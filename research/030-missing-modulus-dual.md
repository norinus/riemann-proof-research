# 연구 030 — 누락 단항식의 정확한 가중 쌍대 증명서
2026-12-02. 독립 RH 증명 미완료. 시작 HEAD dc527e98b5bc8c5a9f377223c8468cacc8617852. 최근 커밋 8건, 연구029의 논증·Python·학습 스크립트·그래프·Lean, 연구026/028, HUMAN_FORMULA_OBJECTIVE 및 neural/model.py를 읽었다. 연구029의 주기 평균 목적함수는 폐기하고 실제 가중 E를 다룬다. 기존 파일 보존.

## 1. 누락 단항식의 정확한 이차 하한 (RH 가정 없음)
f_k(n)=(n mod k)/k, r(n)=1-sum_{k>=2} c_k f_k(n), finite real coefficients, w_j=1/[j(j+1)], E=sum_{j>=1} w_j r(j)^2. Fix K>=2; r=(r(1),...,r(K)). From research028, c_m+mu(m)=sum_{d|m} mu(m/d)(e(d)-e(d-1)), where e(0)=0 and e(j)=r(j) for j>=1. Define a row
    A_mj = 1_{j|m} mu(m/j) - 1_{j+1|m} mu(m/(j+1))
with each term zero unless its divisor condition holds. Then c_m+mu(m)=A_m r. Let T be any set of omitted indices in 2..K (c_m=0 for m in T), A consist of those rows, y_m=mu(m), W=diag(w_j). Hence Ar=y. For T nonempty, A has independent rows: order by index, row m ends at j=m with coefficient 1; taking the largest index in any nontrivial linear combination proves independence. Thus B=A W^{-1} A^T is positive definite. Let q=B^{-1}y and r*=W^{-1}A^T q. Then Ar*=y; for any feasible r, A(r-r*)=0 and r*^T W(r-r*)=q^T A(r-r*)=0. Direct square completion gives
    E >= r^T W r = y^T B^{-1} y + (r-r*)^T W(r-r*).
The formula is exact for the relaxed finite prefix, not necessarily the infinite error. Empty T gives zero relaxed minimum.

## 2. Sharpness and support criterion for finite prefixes
If the allowed index set S contains any L>K and T={2,...,K} minus S, every feasible r is realized by c_m=A_m r-mu(m) for 2<=m<=K, and c_L=L*(1-r(1)-sum_{m=2}^K c_m/m); all other coefficients vanish. Indeed the residual at 1 is r(1), and the divisor inversion of its increments agrees with the prescribed increments up to K. Induction (or Mobius inversion) proves equality at each j<=K. Forbidden low coefficients vanish by Ar=y. Thus for an unbounded S, the minimum prefix error is exactly y^T B^{-1} y, zero iff mu(m)=0 for every omitted m<=K. Every finite prefix is exactly attainable iff S includes every squarefree integer >=2. This is a necessary support condition for E->0, not sufficient for infinite norm approximation. In particular prime and prime-power-only support is impossible: 6 is omitted, mu(6)=1, row coefficients at j=1,3,5,6 are 2,-1,-1,1. The scalar B=8+12+30+42=92 gives
    92 E >= 1.
Omitting 2 yields E>=1/14; omitting 4 alone has zero relaxed lower bound. For omitted indices {6,10,14,15,21}, exact lower bound 106632958/7610948665 (~0.01401046869), stronger than the single omission. Additional constraints can only increase the relaxed minimum.

## 3. Compact formula for multiple missing odd primes
For each missing odd prime p, r(p)-r(p-1)=r(1)-1. The pair of weights w_(p-1), w_p gives
    w_(p-1) a^2 + w_p b^2 >= (b-a)^2/(2p^2)
by weighted square completion (or Cauchy-Schwarz), equality if (p+1)a+(p-1)b=0. Distinct odd prime pairs are disjoint and exclude 1. For any finite set T of such primes let S=sum_{p in T}1/p^2. Then
    2 E >= r(1)^2 + S(1-r(1))^2,
    (1+S)[a^2+S(1-a)^2]-S=((1+S)a-S)^2.
Hence the simple unconditional polynomial relation
    2(1+S)E >= S.
This is the exact relaxed finite prefix optimum when these prime omissions are the only constraints: choose a=S/(1+S), pair differences a-1 and zero weighted pair means, and all other coordinates zero. For infinitely many omitted odd primes pass to increasing finite subsets by monotonicity. For finite-dimensional full support <=N, use primes p>N; resulting lower bound can tend to zero and is not a proof or refutation of RH.

## 4. Exact prefix fits can even have diverging full error
Fix K, L=K+1 and an exact prefix fit with moduli <=L (section 2). Add t to c_L and -2t to c_(2L), which preserves r(n) for all n<L because f_L(n)=n/L and f_(2L)(n)=n/(2L). At n=L the residual increases by t. Choose t=L(L+1)+|r_old(L)|. Then E>=r_new(L)^2/[L(L+1)]>=L(L+1) -> infinity. This explicitly invalidates any inference from exact finite prefix matching to convergence without uniform tail control. It does not show that all exact fits fail.

## 5. Executed verification and limitations
Python 3.13.5, python synthesis/research030.py, 5/5 unittest groups passed in 0.040 s after changing the entry point to propagate failures as a nonzero exit code. 44 finite realization cases K=2..12 with four omission patterns, 11 exact-prefix divergence cases, 4 prime formula cases, 3 single omission cases and 5 nested certificate cases. Exact Fraction arithmetic. Local tested blob 0764759463ea0822c9a7172ab0d42a238fc766f5 equals remote blob verified by fetch. Code commit 942ae685c92ab85f59810db335785a3f873afffc. Curated knowledge graph 15 nodes, 3 negative labels: topological order, duplicate/missing dependencies and open dependency leakage checked on remote JSON, passed. These are human proof labels, not formal certification. No new neural training performed; prioritize incorporating omission constraints as hard filters in future search, not using neural scores as proof. Lean/lake executables unavailable; added scalar square-completion draft with print axioms, no compile or axiom audit claimed. Finite tests are not infinite proofs. Formal independent verification and literature novelty not established.

## 6. Sources, external status, next
Báez-Duarte's integer dilation criterion https://arxiv.org/abs/math/0202141 (2002-02-18 revised); Mobius inversion https://dlmf.nist.gov/27.5 and research028. Proof above uses elementary weighted linear algebra and divisibility, not RH. Related fractional-part inner products literature: https://doi.org/10.1023/B:JOTH.0000018862.38853.fe (2004); no claim of first discovery.
MIT external report https://math.mit.edu/~drew/shortgrh/ checked 2026-12-02, still last updated 2026-11-27 17:27 UTC, reports compact edition checked; CMI https://www.claymath.org/millennium/riemann-hypothesis/ shows Active. No external proof used as premise.
Next: use exact dual certificates to reject unsupported coefficient families, then seek explicit squarefree-support coefficient sequences with a uniform upper bound on actual E, including tails. Neither finite feasibility nor positive lower bounds at fixed dimension imply RH. Independent RH proof incomplete.
