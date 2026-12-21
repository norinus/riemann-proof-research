# 연구 049 — 유한 소수 체를 이용한 무한 배수 반전의 조건 완화
2026-12-21. 독립 RH 증명 미완료. 시작 HEAD bf654a0325ff979f923a6b426d9866278d89562b. 최근 6개 커밋 및 연구048 기록, 합성 코드, 그래프/데이터, 신경망, Lean 초안을 읽었다. 기존 파일을 변경하지 않는다.

## 1. 조건부 정리 (human derivation; not Lean verified)
Let w_n=1/[n(n+1)], r in the real Hilbert space l2(w), D_m(n)=(n mod (m+1))-(n mod m), and K>=1.
Assume <r,D_m>_w=0 for every integer m>K. Define S(n)=sum_{j>=n}w_j r(j), well-defined by Cauchy–Schwarz since sum_{j>=n}w_j=1/n. In particular S(n)->0.
NEW SUFFICIENT CONDITION: sum_{n>=1}|S(n)|<infinity.
Then r(n)=0 for all n>K.

Proof. Let F(m)=sum_{n>=1}w_n r(n)(n mod m), absolutely convergent for each fixed m. Orthogonality implies F(m+1)=F(m) for m>K, so F(m)=F0 for m>=K+1.
Write g(n)=n mod m, g(0)=0. Finite summation by parts gives
sum_{n=1}^N g(n)(S(n)-S(n+1)) = sum_{n=1}^N (g(n)-g(n-1))S(n) - g(N)S(N+1).
Since g is bounded and S tends to zero, the boundary term vanishes. Absolute summability of S justifies the remaining sums. Since g(n)-g(n-1)=1-m*1_{m|n}, we have
F(m)=L-m H(m), L=sum_{n>=1}S(n), H(m)=sum_{j>=1}S(jm).
Therefore H(m)=C/m for all m>K, C=L-F0. Unlike research048, we do not require C=0 in advance or absolute convergence of the double Möbius sum.
For any finite set of primes P let M=product(P), and apply finite inclusion-exclusion:
sum_{d|M}mu(d) H(dm) = sum_{j>=1,gcd(j,M)=1}S(jm) = (C/m) product_{p in P}(1-1/p).
Only finitely many outer terms are used; each inner series is absolutely convergent. Take P to be all primes <=Y. For every fixed j>1 some prime factor is eventually in P; j=1 always survives. Dominated convergence for the absolutely summable series S(jm) shows the middle expression tends to S(m).
The product on the right tends to zero: its reciprocal is the sum of 1/n over integers with all prime factors <=Y, by finitely many geometric series, and is at least sum_{n<=Y}1/n -> infinity. This uses neither RH nor the prime number theorem.
Consequently S(m)=0 for all m>K. Since w_m r(m)=S(m)-S(m+1), r(m)=0 there. QED.

## 2. Application and weaker regularity
The residual r_* from orthogonal projection onto the closure of the normalized affine family in research048 has r_*(1)=0 (continuous coordinate evaluation) and is orthogonal to all D_m for m>=2. If S_* is absolutely summable then the above theorem with K=1 implies r_*=0 and hence RH via the normalized integer Baez-Duarte criterion used in prior research. S_* in l1 is OPEN. The theorem does not show it.
With A(N)=sum_{n<=N}r(n), the weaker log estimate A(N)=O(N/(log N)^(1+delta)) for some delta>0, N>=2, suffices. Indeed summation by parts gives S(n)=-A(n-1)w_n+sum_{j>=n}A(j)(w_j-w_{j+1}), since A(N)w_N tends to zero. Using w_j-w_{j+1}=2/[j(j+1)(j+2)] and log monotonicity gives |S(n)|=O(1/(n(log n)^(1+delta))) for n>=3. The last series converges by integral comparison. This relaxes research048's power-saving A(N)=O(N^(1-epsilon)). Neither the new log estimate nor the earlier power estimate is established for r_*.
The logic is conditional and not an independent RH proof. Novelty relative to literature is not established.

## 3. Exact failure example for a weaker condition
Define r(1)=0; r(n)=1/j on 2^j<=n<2^(j+1), j>=1. Then r(n)->0 and |r(n)|<=1; E<=1/2, A(N)=o(N) (Cesaro), also A(N)=O(N/log N) by splitting at sqrt(N).
For n in block j, S(n)>=sum over the next block w_k/(j+1)=1/[(j+1)2^(j+2)]. Summing over 2^j terms in block j gives >=1/[4(j+1)]. Thus sum S(n)=infinity by harmonic divergence. This is a witness that weighted Hilbert membership plus even A=o(N) or A=O(N/log N) does NOT imply the new summability condition. This witness is not asserted to be orthogonal to D_m, nor an RH counterexample.
The example separates the conditions but does not prove sharpness for stationary residuals. It is also a negative training example.

## 4. Reproducible implementation and tests
synthesis/research049.js uses exact BigInt rational arithmetic. Executed function body and replayed remotely retrieved code: 672 finite sieve identities, 66 complete finite-support collapses, 96 Abel identities, 7 rational finite Euler products, 20 dyadic block lower bounds and 6 invalid-input/graph rejections. All passed. Finite tests do not certify an infinite theorem.
Graph: 15 nodes, 12 edges, no eligible verified premises. Open assumptions are kept separate from draft derivations and finite tests. Data/research049-dependencies.json records exact examples and outputs.
Lean scalar draft lean/Research049.lean only. Local command lookup found no lean/lake/elan. Python 3.13.5 and Node v22.16.0 available; git ls-remote failed DNS resolution, while GitHub connector worked. No Lean build, kernel/axiom check, CI, independent peer review, or Node CLI execution was performed.

## 5. Neural search audit
neural/research049_rank.js reuses the 40 stored examples from research048 and the same small tanh MLP (6 inputs, 8 hidden units), but holds out each of the four distinct coefficient vectors in turn. 160 epochs per fold, 640 total. Actual function execution and remote replay performed. Inconclusive rows are excluded from training, not labeled as negative. Features and standardization use training rows only. Stored certificates are evaluation labels only and do not authorize a live update.
Five held-out cases: MLP versus ascending-index baseline, 0 wins, 4 ties, 1 loss. On positive_mean, MLP chose m=3 (stored certified drop ~0.0003709294) versus baseline m=2 (~0.2099286004). For exact_prefix_4, both chose m=5, missing the better m=6. All training losses fell but no ranking benefit was demonstrated. The baseline should remain default until larger family-disjoint evaluation shows improvement. The original PyTorch theorem ranker was not modified. Dataset is very small.

## 6. Sources and next work
https://arxiv.org/abs/math/0202141 (Báez-Duarte, integer criterion).
https://math.mit.edu/~drew/alpoge-anon-claude/index.html (checked 2026-12-21: last update Dec 16, 448 checks and 50 closure replays passed, external results only).
https://www.claymath.org/news/millennium-prize-problems-update/ (Dec 4 statement).
https://www.claymath.org/millennium/riemann-hypothesis/ (Active, checked Dec 21).
No external AI proof used as a premise. No restricted data or external paper text published.
Next: exploit orthogonality to derive absolute summability of S_* or sufficient cancellation by a different method, not assume it. Investigate whether stationary equations force additional tail regularity beyond general l2(w); consider Mellin/Dirichlet transforms and weighted operator bounds. Formalize the whole finite-prime filter and dominated convergence argument when a functioning pinned Lean environment is available. Independent RH status remains OPEN.
