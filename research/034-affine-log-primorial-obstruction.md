# 연구 034 — 로그 일차다항식 소수곱 계수군의 실패 정리
2026-12-06. 독립 RH 증명 미완료. 시작 HEAD e5f7d67f634ab1dcc13b5a9762b0d8b22b1a18f5. 최근 8개 커밋, 연구033 문서·Python·지식 그래프·Lean 초안, neural/model.py 검토.

## 1. Scope and theorem
Let integer y tend to infinity, Q=prod_{p<=y}p. For 1<d|Q use c_d=-mu(d)(a+b log d), with arbitrary real a,b depending on y. This is exactly degree <=1 in log(d)/log(Q) after rescaling b. Add arbitrary finite real corrections h_k at k>=Q (additive also at Q); no other moduli. Define f_k(n)=(n mod k)/k, r(n)=1-sum total c_k f_k(n), E=sum_{n>=1}r(n)^2/[n(n+1)].
**Theorem: the infimum of E in this family tends to 1, not 0.** No a priori parameter bounds are assumed. This is a human derivation, not a Lean-certified result or an RH proof. Degrees >=2 in the logarithmic variable are not covered.

## 2. Exact compression
Write P(d)=a+b log d, delta=phi(Q)/Q, H=sum_{p<=y}log(p)/(p-1), S=sum_{d|Q}mu(d)P(d)/d, t=S-sum_{k>=Q}h_k/k. Including d=1 does not change r since f_1=0. The finite Euler product and its derivative give
    S=delta(a-bH).
For 1<=n<Q, corrections contribute only their linear term:
    r(n)=1+tn-sum_{d|Q}mu(d)P(d)floor(n/d).
Use the classical identities mu*1=epsilon and (mu log)*1=-Lambda; the second follows by applying the product rule log(n)=log(d)+log(n/d) to the first convolution and convolving with mu. Put psi(n)=sum_{j<=n}Lambda(j). If n<2y, the only positive squarefree d<=n not dividing Q are primes p>y. Each has floor(n/p)=1 and mu(p)=-1. Therefore, for n<min(2y,Q),
    r(n)=1-a+tn+b psi(n)-sum_{y<p<=n}(a+b log p).                 (1)
For n<=y the last sum vanishes. These are exact identities.

## 3. Uniform parameter bounds and far block
Consider any candidate with E<=1. Each fixed r(j) has abs(r(j))<=sqrt(j(j+1)). For y>=3, equation (1) at 1,2,3 yields
    r(3)-2r(2)+r(1)=b log(3/2).
Hence b=O(1), then t=O(1) from r(2)-r(1)=t+b log 2, and a=O(1) from r(1)=1-a+t. All bounds uniform over E<=1.
On Q/2<=n<Q,
    r(n)=1+(t-S)n+sum_{d|Q}mu(d)P(d){n/d}.
The last sum in absolute value is bounded by M=tau(Q)(abs(a)+abs(b)log Q), where tau(Q)=Q^o(1). Indeed tau(Q)=prod_{p<=y}2 and for every epsilon>0, 2<=p^epsilon for all sufficiently large primes. The sum of weights 1/[n(n+1)] on this far block is exactly 1/Q. Some n in the block has abs(r(n))<=sqrt Q. Since n>=Q/2,
    abs(t-S)<=2(sqrt Q+1+M)/Q=o(1/log y).                       (2)
Here log Q~y by the unconditional prime number theorem (PNT), or Chebyshev bounds suffice for this step.

## 4. Early block and Mertens constant
On ceil(y/2)<=n<=y the sum of weights is bounded below by a positive absolute constant times 1/y, hence some n in the block has abs(r(n))=O(sqrt y). Equation (1), bounded a, and unconditional PNT psi(n)/n->1 imply
    t+b=o(abs(b))+O(y^-1/2).                                    (3)
The little-o coefficient is uniform: sup_{n>=y/2}abs(psi(n)/n-1)->0. By Mertens' first and third theorems,
    H=log y+O(1), delta log y->C=e^(-gamma).
The difference between H and sum log(p)/p is bounded by the convergent sum over integers n>=2 of log(n)/(n(n-1)).
Also 1/2<C<1: gamma>0, and gamma<=H_5-log 5<log 2 (H_5=137/60<log 10). The standard bounds on gamma follow from integral comparison of harmonic sums.
Combining (2), (3), and S=delta(a-bH),
    (1-delta H)b+delta a=o(abs(b))+O(y^-1/2)+o(1/log y).
Since 1-delta H->1-C>0 and a=O(1), absorb the small multiple of abs(b) to obtain b=O(1/log y). Multiplying by log y gives
    (1-C)b log y+Ca=o(1),                                      (4)
and (3) now gives t+b=o(1/log y). All estimates uniform over E<=1.

## 5. Prime boundary contradiction
Use the block ceil(3y/2)<=n<=floor(7y/4), contained in n<min(2y,Q) for large y. The total weight is again bounded below by a positive constant times 1/y, so choose n with abs(r(n))=O(sqrt y).
For all n in this block,
    1-a+tn+b psi(n)=o(y/log y)
by the estimates of Section 4 and uniform PNT on the block.
Also
    sum_{y<p<=n}(a+b log p)
      =(a+b log y)(pi(n)-pi(y))+o(y/log y).
Indeed log(p/y)=O(1), b=O(1/log y), and pi(2y)=O(y/log y).
PNT gives pi(n)-pi(y)>=pi(3y/2)-pi(y)~y/(2 log y). Substitution into (1) at the selected n forces
    a+b log y=o(1).                                             (5)
Combining (4) and (5) gives (1-2C)a=o(1). Since C>1/2, a->0, then b log y->0, b->0, t->0, uniformly. This is the concise obstruction: the two asymptotic linear equations in a and b log y have only the zero limiting solution.
For fixed n, equation (1) then implies r(n)->1 uniformly. For any fixed K, liminf of the energy infimum is >=sum_{n=1}^K 1/[n(n+1)]=K/(K+1). Candidates with E>1 cannot improve the infimum, since all coefficients zero gives E=1. Let K->infinity. QED.
The failure is caused by the change in the available divisor set at y, not merely by poor conditioning of polynomial interpolation. The theorem neither rules out higher logarithmic degrees nor arbitrary coefficient families nor RH itself.

## 6. Executed validation, graph, and limitations
Python 3.13.5, python synthesis/research034.py: 3/3 unit tests passed (0.239 s). Twelve combinations of y and parameters checked using exact Fraction arithmetic with additive integer weights replacing prime logarithms, to validate the finite algebra (Euler product, boundary identity, far-block inequality). This is not a numerical check of logarithmic asymptotics. Three rational boundary-factor examples and five scope-filter classifications checked. Remote Python blob b229cb90fbb280a8943409ce4063e11aa51cef82 matched local git hash-object. Graph: 13 nodes; JS executed topological/unique ID/open dependency audit before writing. The separate deterministic rejection predicate trusts declared family metadata, does not prove arbitrary programs satisfy it, and is not integrated into the neural pipeline. No new neural training. No Lean or Lake executable present; Lean algebra fragment drafted only; no formal compilation or axiom audit. No independent referee or novelty search sufficient to claim priority. No RH or external RH proof used as a premise.
 
## 7. Sources and next
- Baez-Duarte integer dilation criterion, https://arxiv.org/abs/math/0202141 (Research031 discrete reduction).
- Unconditional PNT: https://dlmf.nist.gov/25.16 ; formal Isabelle literature https://isa-afp.org/entries/Prime_Number_Theorem.html (not our Lean verification).
- Mertens first/third theorem: https://zteitler.github.io/analytic-number-theory-notes/sec-mertens.html .
- External MIT report https://math.mit.edu/~drew/shortgrh/ checked 2026-12-06: last update 2026-11-27 17:27 UTC, reports external compact proof verification; not reproduced here. https://www.claymath.org/millennium/riemann-hypothesis/ still Active. Independent project remains incomplete.
Next: investigate the boundary conditions for log-polynomials of degree 2 or larger, using the exact truncated convolution and multiple blocks, or switch to a different arithmetic coefficient family. Seek an unconditional upper bound E<=h(y)->0, not merely another RH equivalence. The affine result gives a principled exclusion but not a proof of RH.
