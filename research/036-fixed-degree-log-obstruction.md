# Research 036 — all fixed degrees of logarithmic primorial weights
2026-12-08. Independent RH proof incomplete. Starting HEAD 5fcf1cb0488e75b743a7b674a05419d7b953c314; inspected eight recent commits, Research035 note/code/graph and neural/model.py. This generalizes Research035, with no need for a separate convolution identity at each degree.

## Statement (human proof, pending independent and formal review)
Fix any nonnegative integer m. Let integer y tend to infinity and Q=prod_{p<=y}p. For 1<d|Q use c_d=-mu(d)P(log d), P(z)=sum_{j=0}^m a_j z^j, with arbitrary real coefficients depending on y. Allow arbitrary additional finite real corrections h_k at k>=Q (additive at Q), no other moduli. Let f_k(n)=(n mod k)/k, r(n)=1-sum total coefficients f_k(n), E=sum_{n>=1} r(n)^2/[n(n+1)]. Then inf E over this family tends to 1. Indeed, for E<=1 all a_j and the linear drift t defined below are O_{m,A}(log^(-A) y) for each fixed A>0. Same family if the variable is log(d)/log Q. This is not a rejection of all polynomial proofs, not a counterexample to RH.

## 1. One summatory lemma for every fixed degree
Use only the classical unconditional Mertens bound M(x)=sum_{d<=x}mu(d)=O_B(x/log^B x) for every fixed B>0. It follows, for example, from M(x) << x exp(-c sqrt(log x)); see the source below. For j>=0 fixed put g_j(d)=mu(d)(log d)^j (with zeroth power 1), G_j(x)=sum_{d<=x}g_j(d). Partial summation (for j=0 use M directly) with a stronger exponent gives G_j(x)=O_{j,B}(x/log^B x) for every B. In the integral, split at sqrt x to control the small range; the large range has log t comparable to log x. Hence C_j=sum_{d>=1}g_j(d)/d exists as an ordinary, generally not absolutely convergent series; tail O_{j,A}(log^(-A) x) by partial summation with exponent A+2.

Set T_j(x)=sum_{d<=x}g_j(d) floor(x/d) and h=floor sqrt x. The exact Dirichlet hyperbola identity is
    T_j(x)=sum_{d<=h} g_j(d) floor(x/d)+sum_{k<=h} G_j(x/k)-h G_j(h).
The first term is x sum_{d<=h}g_j(d)/d + O_j(h(1+log x)^j); the second is O_{j,B}(x log^(1-B) x), since x/k>=sqrt x and sum_{k<=h}1/k=O(log x); the third is O_{j,B}(x/log^B x). Replacing the truncated series by C_j costs O_{j,A}(x/log^A x). Increase B as needed. Thus
    T_j(x)=C_j x+O_{j,A}(x/log^A x)     (1)
for every fixed j,A. In particular T_0(x)=1 and C_0=0, by mu*1=epsilon. No analytic continuation of a differentiated Dirichlet series, no RH, no unproved uniformity in j. For m=2 this recovers the form of Research035 without computing C_2.

## 2. Exact boundary formula and coefficient bounds
Set S=sum_{d|Q}mu(d)P(log d)/d and t=S-sum_{k>=Q}h_k/k. As n<Q, correction fractions equal n/k. For n<min(2y,Q), squarefree d<=n omitted from Q can only be primes p>y; floor(n/p)=1 and mu(p)=-1. Therefore
    r(n)=1+tn-sum_{j=0}^m a_j T_j(n)-B(n),
    B(n)=sum_{y<p<=n} P(log p).         (2)
For every fixed prime p<=y, p<Q, the exact jump is
    r(p)-r(p-1)=t+P(log p)-P(0).
Take m+1 fixed distinct primes for y large. Their logs are distinct, so the Vandermonde system bounds t,a_1,...,a_m uniformly for E<=1, because |r(n)|<=sqrt(n(n+1)) at fixed n. r(1)=1-a_0+t bounds a_0. Constants depend on m. This does not assume bounded input coefficients or correction mass.

## 3. Remove drift with an early block
Each fixed interval [u y,v y], 0<u<v, has total integer weights comparable to 1/y, hence contains a point with |r(n)|=O(sqrt y) when E<=1. PNT implies Q>2y eventually. With B=0 on [y/2,y], (1),(2) and bounded coefficients imply
    t-sum_j a_j C_j=O_{m,A}(log^(-A) y)
for every fixed A. Consequently throughout [y,2y), the part 1+tn-sum_j a_j T_j(n) is O_{m,A}(y/log^A y).

## 4. Boundary moments at arbitrary fixed degree
Write L=log y and P(L+z)=sum_{j=0}^m U_j z^j. Choose m+1 ordered closed intervals of positive length, with strictly positive gaps, inside (1,2), fixed independently of y (e.g. interval i=1..m+1 from 1+(2i-1)/(2m+4) to 1+2i/(2m+4)). Pick one low-residual integer point n_i in each scaled interval and put v_i=n_i/y. Then B(n_i)=O_{m,A}(y/L^A).
The unconditional PNT estimate pi(x)=li(x)+O_B(x/log^B x), partial summation on [y,2y] and P(log x)=O_m(L^m), derivative O_m((1+L)^m/y), give uniformly
    B(n)=y integral_1^(n/y) P(L+log u)/(L+log u) du + O_{m,A}(y/L^A).
Use a stronger PNT exponent to absorb the polynomial factors; no boundedness of U_j is assumed. Thus M U=O_{m,A}(L^-A), with M_ij=integral_1^v_i [L/(L+log u)](log u)^j du (j=0,...,m), increasing the error exponent by one.
Consecutive row differences (using original preceding rows) give disjoint ordered integration intervals I_i=[v_(i-1),v_i], v_0=1, and determinant
    det M = integral_(product I_i) product_i [L/(L+log u_i)]
                    product_(i<j)(log u_j-log u_i) du_1...du_(m+1) > 0.
This follows by multilinearity, Fubini on compact intervals and the ordinary Vandermonde identity. For L>=1 weights are bounded below by 1/(1+log 2). The unweighted integral is continuous and strictly positive on the compact product of allowed v_i ranges; it has a positive minimum depending on m. Entries are uniformly bounded. The adjugate formula bounds M inverse uniformly for fixed m. It is not a bound uniform as m increases.
Hence all U_j=O_{m,A}(L^-A). Undo the shift P(z)=sum U_j(z-L)^j using the binomial theorem, taking exponent A+m to absorb factors L^m. All a_j and then t are O_{m,A}(L^-A).

## 5. Conclusion
For each fixed n, (2) gives r(n)->1 uniformly over E<=1. The zero candidate has E=1. For fixed K the infimum has liminf >=sum_{n=1}^K 1/[n(n+1)]=K/(K+1). Let K tend to infinity. The infimum tends to 1. In particular, eventual bounded degree cannot achieve E->0; more generally an E->0 sequence in this family must have degree tending to infinity (otherwise a bounded-degree subsequence contradicts the theorem). No converse is proved. This rules out the specified family, not RH, not all low-degree mathematical formulas.

## 6. Validation and audit
Executed JS BigInt tests: 1152 exact hyperbola identities (j=0..8, x=1..128), 612 exact boundary identities, 162 prime-jump identities, 6 ordered discrete moment determinant identities (degrees 0..5, cumulative rows checked). Formal additive integer weights replace real log in the arithmetic tests; finite tests do not verify PNT or limits. Script synthesis/research036.js. Dependency graph: 15 nodes, uniqueness, missing dependencies, cycles, open-premise checks executed. Negative label pending formal review; no neural retraining or production filter integration. Lean and Lake not found in execution environment; Research036.lean is uncompiled algebraic fragment, not an analytic proof. No formal axiom audit, no independent peer review, no priority claim. All new paths preserve old files. No secrets.

## Sources and open direction
- Baez-Duarte integer dilation criterion https://arxiv.org/abs/math/0202141 ; discrete reduction in Research031.
- Nicol Leong, 2025, https://doi.org/10.1017/S0004972725000188 (unconditional Mertens exponential decay, much stronger than the arbitrary inverse-log decay used).
- Johnston and Yang, 2023, https://doi.org/10.1016/j.jmaa.2023.127460 (unconditional PNT error for pi).
- MIT Sutherland external compact Lean verification https://math.mit.edu/~drew/shortgrh/ checked 2026-12-08, page reports checks finished, updated 2026-11-27 17:27 UTC. Clay https://www.claymath.org/millennium/riemann-hypothesis/ still lists Active. Not independently reproduced locally and not a premise.
Next: stop iterating fixed log degrees; investigate weights with a moving prime-boundary profile or corrections below Q. Prioritize a certified upper bound E_N->0 for unrestricted coefficients, rather than more obstructions. Growing-degree estimates require explicit dependence on m of the summatory and inverse-moment constants. RH remains unproved in this project.
