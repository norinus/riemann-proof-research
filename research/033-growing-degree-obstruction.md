# 연구 033 — 증가 차수 다항식에 대한 정량적 실패 정리
2026-12-05. 독립 RH 증명 미완료. 시작 HEAD 390b57c4683c51ba3d09894b1843713da19ff576. 최근 8개 커밋, 연구 031/032의 문서, 연구032 코드/그래프/Lean 초안, 신경망 model.py 및 train_research029.py, 인간 중심 공식 목표를 검토했다.

## 1. 정리 (적용 범위)
Let integer y tend to infinity, Q=prod_{p<=y}p, delta=phi(Q)/Q, tau=2^pi(y). In the Research032 family take c_d=-mu(d)P_y(d/Q) for divisors 1<d|Q; permit arbitrary finite real corrections b_k only at k>=Q. Let m=m(y) be a degree bound for the real polynomial P_y; coefficients are not bounded a priori. Define f_k(n)=(n mod k)/k, r(n)=1-sum total c_k f_k(n), E=sum_{n>=1}r(n)^2/[n(n+1)].
For every fixed 0<c<1/2, uniformly over m<=c log Q/log y, the infimum of E tends to 1. Consequently any sequence in this family with E->0 necessarily satisfies
    liminf m(y) log y / log Q >= 1/2.
The statement is an obstruction, not a sufficient condition for convergence. It does not exclude other polynomial variables, arbitrary smaller moduli, or all polynomial proofs. The degree may grow without bound under the indicated restriction.

## 2. Elementary quantitative interpolation
Take m+1 distinct primes p_0<...<p_m<=y with Q/p_i>1. The Fourier extraction in Research032, Section 2, is pointwise in m and requires no fixed degree:
    |P_y(1/p_i)| <= 10 sqrt(Q E + 1/Q).
For Lagrange basis L_i(X)=prod_{j!=i}(p_j X-1)/(p_j/p_i-1), its coefficient l1 norm is exactly
    ||L_i||_1 = p_i^m prod_{j!=i}(p_j+1) / prod_{j!=i}|p_j-p_i|.
All numerator coefficients alternate signs, so the equality follows by expanding the product. Sorted distinct integers have |p_j-p_i|>=|j-i|, hence
    ||L_i||_1 <= [y(y+1)]^m/[i!(m-i)!].
Summing and using the binomial theorem,
    L = [2y(y+1)]^m/m!,
    ||P_y||_1 <= L max_i |P_y(1/p_i)| <= 10 L sqrt(Q E+1/Q).
The integer power condition (2y)^(8m)<=Q implies L<=Q^(1/4), since L<=(2y)^(2m). This is an exact sufficient condition for an interpolation estimate; it does not decide finite candidates' E.

## 3. Main asymptotic argument
Write P_y=a0+h, A=sum_{j>=1}|a_j|. For E<=1, A<=15 L sqrt Q (Q>=1). Use Research032's pointwise residual identity
    r(n)=1-a0 C_Q(n)+tn+eta(n),  1<=n<Q,
    |eta(n)|<=A tau min(1,n/Q).
Here C_Q counts coprime positive integers <=n, t=a0 delta-sum b_k/k. On n<=y, C_Q(n)=1. With weights 1/[n(n+1)], completing the square on the early block gives V~y, T<=y and
    |t| sqrt V <= sqrt E + A tau sqrt T/Q,
so t=O(y^(-1/2)+A tau/Q), with absolute constants independent of m. On Q/2<=n<Q, C_Q(n)>=phi(Q)/2 and the weights sum to 1/Q. The same triangle inequality as Research032 gives
    |a0| <= 2(1+Q|t|+A tau+sqrt(QE))/phi(Q).
Research031 proves delta sqrt y->infinity by the elementary product bound delta^12 ceil(y/6)^5>=3^(-17). Also tau/delta=Q^{o(1)} by comparing each prime factor 2/(1-1/p) to p^eps for all sufficiently large p. Therefore a sufficient condition for uniform t->0, a0->0, eta(n)->0 for every fixed n, under E<=1, is
    L tau/(delta sqrt Q) -> 0.
In fact the bound for |a0| is O(1/(delta sqrt y)+L tau/(delta sqrt Q)); terms 1/(Q delta) and 1/(sqrt Q delta) are absorbed since L>=1. The bound for t and fixed-n eta also vanishes under the same condition. Thus r(n)->1 uniformly for fixed finite prefixes. For every fixed K the energy has liminf >=K/(K+1); taking K->infinity yields liminf>=1. Zero coefficients give E=1, and E>1 never improves the infimum. This proves the stated obstruction whenever the sufficient condition holds uniformly.

## 4. Degree growth
Classical unconditional Chebyshev bounds give log Q=Theta(y). A formal source for explicit bounds is https://isa-afp.org/entries/Chebyshev_Prime_Bounds.html (Manuel Eberl, 2024; this is an Isabelle formalization, not a new Lean check by this project).
Let M=floor(c log Q/log y) for fixed 0<c<1/2. Since log Q<=pi(y)log y, for large y M+1<=pi(y) and Q/p_i>1. Also M=Theta(y/log y). The sequence L_m=[2y(y+1)]^m/m! is increasing for 0<=m<=M, since the ratio is 2y(y+1)/(m+1)>1. The elementary integral comparison log(M!)>=M log M-M gives
    log L_m <= log L_M <= M log(2e y(y+1)/M)
               <= (c+o(1)) log Q.
Thus L_m tau/(delta sqrt Q)<=Q^(c-1/2+o(1))->0 uniformly in m<=M. The proof of Section 3 applies. If a sequence with E->0 had liminf of the degree ratio below 1/2, take a fixed c<1/2 above that liminf and apply the obstruction along a subsequence; contradiction. This gives the necessary degree-growth inequality. The simpler exact condition of Section 2 also suffices asymptotically without using Chebyshev growth for the degree estimate (provided evaluation nodes exist, automatic for large y under that condition).

## 5. Executed checks and scope-aware ranking
Python 3.13.5: python synthesis/research033.py, 4/4 unit tests passed (0.020 s). Exact rational checks: 8 interpolated polynomials, 36 Lagrange basis norms and their individual upper bounds, 154 (y,m) threshold cases (four assertions each), 7 candidate records including 2 family rejections and 5 retained, 12 graph nodes audited for topological order/unique IDs/direct open-premise leakage. Tested Python and JSON git blob hashes 2ef9ade71d8d078b407c4ec05c8c6c0dffd70c56 and 7958326d357763f197b3308f80b875d14aa5e7fd matched remote. No finite numerical test is an infinite proof.
The adapter rank_candidates filters declared asymptotic families under precisely the proved scope before ranking remaining candidates by supplied scores. It trusts metadata: the actual schedule bound must be established separately; it does not infer or prove it from arbitrary code, and must not be applied to a single finite polynomial. High neural score cannot override a rejected family. Other variables and unclassified policies remain unknown, not accepted proofs. The adapter is separate from the existing neural model; no end-to-end integration or neural retraining this run. The Lean draft only states the integer power reduction; lean/lake absent locally, no Lean compilation or formal axiom audit. Human argument uses finite Fourier sums (032), real algebra, binomial theorem, factorial bounds, Chebyshev bounds, and elementary limits. No RH or external RH proof as premise. Literature priority and independent peer review not established.

## 6. Sources and next
Baez-Duarte integer dilation criterion: https://arxiv.org/abs/math/0202141 ; discrete reduction Research031. External official MIT report https://math.mit.edu/~drew/shortgrh/ checked 2026-12-05; page last updated 2026-11-27 17:27 UTC, reports external compact proof verification, not reproduced here. CMI https://www.claymath.org/millennium/riemann-hypothesis/ still Active on 2026-12-05. External verification is not this project's independent proof.
Next: deprioritize the d/Q low-degree family and test an independently justified alternative, such as log(d)/log(Q) with a different interpolation/energy argument; seek unconditional upper bound E<=h(y)->0 rather than adding more equivalent RH targets. No success or failure is implied at degree ratio >=1/2. Full independent RH proof remains incomplete.
