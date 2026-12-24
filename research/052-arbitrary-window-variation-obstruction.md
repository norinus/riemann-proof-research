# 연구 052 — 임의 폭 소수 체 결합의 계수 총변동 하한

2026-12-24. Independent RH proof: OPEN. Starting HEAD c2706755564b12bebec05e8e7e01c7a022f246e4. Read five recent commits, research051 note/JS/Python/graph/Lean and research050 note. No existing file modified. This extends 051 beyond 5Z<Y^2 at the price of a coefficient-growth condition.

## 1. Human derivation, not kernel-verified

Let m>=2, finite cutoffs y_i>=Y>=2 with no upper restriction, real a_i with sum a_i=1. Let alpha_y=prod_{p<=y}(1-1/p), C_y(j) count integers 1..j coprime to the primorial, A=sum a_i alpha_{y_i}, T=sum |a_i|, h(j)=Aj-sum a_i C_{y_i}(j). As in 050, G mixture has squared norm m*e, e=sum_{j>=1} h(j)^2/[j(j+1)]. Each h is bounded for each finite mixture: inclusion-exclusion gives a finite sum of fractional parts; no uniform bound in the coefficients is assumed.

For j<=Y, h(j)=Aj-1. By (x-1)^2>=x^2/2-1 and summation from ceil(Y/2) to Y, e>=Y*A^2/8-2/Y (same prefix argument as 051, not needing an upper cutoff).

Set f(x)=h(floor x) for x>=1. Then e=int_1^infty |f(x)|^2/x^2 dx exactly. For complex s with Re s>0, M(s)=int_1^infty f(x)x^(-s-1) dx is holomorphic (bounded f for the fixed mixture; compact subsets give integrable majorants also after differentiation).
Write P_y(s)=prod_{p<=y}(1-p^(-s)). On Re s>1, finite inclusion-exclusion and the absolutely convergent floor integral yield

s M(s)=zeta(s) [ A - sum_i a_i P_{y_i}(s) ].

Indeed int_1^infty floor(x/d)x^(-s-1) dx=d^(-s) zeta(s)/s for positive integer d, by summing the step indicators. Extend to Re s>0 by the identity theorem; at s=1 the bracket vanishes, removing the simple pole. No infinite Euler product used in the critical strip.

For real 1/2<s<1, P_y(s)>0 and decreases with y, hence |sum_i a_i P_{y_i}(s)|<=T P_Y(s).

On [1,Y), f(x)+1=A floor x. On [Y,infty), split f+1 and apply Cauchy-Schwarz to f/x and x^(-s). Therefore

|s M(s)+1| <= s |A| Y^(1-s)/(1-s) + Y^(-s) + s sqrt(e/(2s-1)) Y^(1/2-s).

Combining these gives the necessary inequality
1 <= [s Y^(1-s)/(1-s)+|zeta(s)|] |A| + Y^(-s) + s sqrt(e/(2s-1)) Y^(1/2-s) + |zeta(s)| T P_Y(s).

If e<=B uniformly, |A|<=sqrt(8(B+2/Y)/Y), so every term except the last tends to zero. Real zeta(s) is finite and nonzero here by the alternating eta series (strictly positive numerator, negative denominator). For sufficiently large Y, T >= 1/[2 |zeta(s)| P_Y(s)]. P_Y(s)<=exp(-sum_{p<=Y}p^(-s)). By the unconditional PNT, sum_{Y/2<p<=Y}p^(-s) >= c_s Y^(1-s)/log Y for sufficiently large Y, with a positive constant. Thus

log T >= c'_s Y^(1-s)/log Y

eventually for every fixed s in (1/2,1). In particular bounded or polynomial T is impossible for bounded e even for unbounded cutoff width; for every fixed 0<epsilon<1/2, choose s=1/2+epsilon. This does NOT exclude superpolynomial signed combinations of unrestricted size. It does not prove RH or its negation. No off-line zero hypothesis or RH-dependent prime error bound used. Bounded e itself would force the desired step pointwise as A->0. The earlier narrow-window theorem remains stronger for its window because it imposes no T restriction.

## 2. Exact finite certificate at s=3/4

For integer b>=1, L>=2, suppose e<=b^2 and all cutoffs >=Y=L^4. Then |A|<=3(b+1)/L^2. Alternating eta satisfies |eta(3/4)|<=1; 2^(1/4)>7/6 (7^4<2*6^4) so |zeta(3/4)|<6. Also (3/4)sqrt(2)*b<=2b. The preceding necessary inequality implies

6 T P_Y(3/4) >= 1-(11b+9)/L -18(b+1)/L^2-1/L^3 =: N.

For any integer 2<=R<=Y, let k_p=ceil(p^(3/4)), computed by integer fourth-power comparison. Then P_Y(3/4)<=U_R=prod_{p<=R}(k_p-1)/k_p. For N>0, T>=N/(6 U_R). This rational bound uses no floating point or PNT. If N<=0, report inconclusive, not a successful certificate. Exact certificate floors:
b=1,L=32,R=32768: 213;
b=1,L=64,R=65536: 1096;
b=1,L=64,R=100000: 2061;
b=1,L=64,R=200000: 6394;
b=2,L=64,R=200000: 4733.
They are conditional lower bounds on T given an energy budget, not observed coefficient values or proof of a feasible mixture. Arbitrary upper cutoffs are allowed. For a budget on the full squared norm divide by m before choosing b.

## 3. Tests and audit

Executed JS function body: 17984 integer root checks, 8 product monotonicity checks, 3 case assertions, 6 rejection tests. JS CLI and remote replay not executed. Independently ran Python 3.13.5 CLI using trial division (not the JS sieve) and double integer sqrt, exact integer products: 17984 root checks, 10 case checks and 1 zeta constant check; local executed blob a1bff197d69135458f735015ef82c5890b7c8796 matches fetched remote blob. Tests only concern finite arithmetic. Graph 13 nodes, 13 edges, acyclic and no missing dependencies, no verified eligible nodes. New negative training examples and rational prefilter recorded; no neural retraining or integration performed (do not repeat previous tiny dataset). Proposed gate rejects only if both energy and variation budgets contradict the certificate. Lean scalar draft only; no Lean/Lake/Elan executables; no root lean-toolchain or AGENTS.md found, README.md query 404. Direct git DNS failure; connected GitHub working. No Lean build/kernel/axiom audit/CI, no independent peer review or novelty claim. No paid execution or permission change.

Reproduction: node synthesis/research052.js; python synthesis/research052_crosscheck.py (Python CLI actually run).

Sources: https://dlmf.nist.gov/25.2 (zeta continuation and eta); https://dlmf.nist.gov/27.2 (PNT); https://arxiv.org/abs/math/0202141 (integer criterion). External proof verification: https://leanprover-community.github.io/blog/posts/riemann-hypothesis/ (Nov 21 official certification); https://math.mit.edu/~drew/shortgrh/ (Nov 27 checks); https://www.claymath.org/millennium/riemann-hypothesis/ (Active). Rechecked Dec 24; external results not imported into independent proof.

Next: instead of attempting polynomially bounded signed mixtures across ever wider cutoffs, investigate whether very large T is intrinsically incompatible with norm bounds or construct alternative basis. Distinguish necessary instability from a proof of impossibility of every approximation. Independent RH remains OPEN.
