# Research 038 — finite Gram coercivity and global weak greedy convergence to the infimum
2026-12-10. Independent RH proof incomplete. Starting HEAD 058a19755e2839e5b18152fb2e9a86648b5e3bf9. Read eight recent commits, Research037 note, JS, graph, Lean and neural/model.py. This session establishes a finite-dimensional rate and a global algorithmic convergence theorem to the distance, NOT a proof that the distance is zero.

## 1. Setting and exact triangular inverse
Use the notation of Research037: w_n=1/[n(n+1)], f_k(n)=(n mod k)/k, h_k=f_k-(k+1)/k*f_(k+1), D_k=||h_k||_w^2>0, r0=1-2f_2. Work in real weighted ell^2; all sums involving finite coefficient families converge. Let v=sum_(k=2)^N t_k h_k and write v=sum c_k f_k. Then c_2=t_2, c_k=t_k-k/(k-1)t_(k-1) (3<=k<=N), c_(N+1)=-(N+1)t_N/N and sum c_k/k=0. In particular v(1)=0. By taking the first difference of f_k, Delta v(d)=-sum_(j|d,j>=2)c_j. Möbius inversion gives c_j=-sum_(d|j,d>=2)mu(j/d) Delta v(d). Telescoping the coefficient relation and interchanging two finite sums gives the explicit inverse:
 
    t_k = -k sum_(d=2)^k [Delta v(d)/d] sum_(m<=k/d) mu(m)/m.       (1)

This uses only the prefix v(1),...,v(k), and proves linear independence without analytic estimates.

## 2. Quantitative coercivity (new project result)
Set E_N(v)=sum_(n=1)^N w_n v(n)^2. For d>=2, 1/d^2<=2w_d and 1/d^2<=w_(d-1). Hence sum_(d=2)^k (Delta v(d)/d)^2 <= 6 E_N(v). Also |sum_(m<=k/d)mu(m)/m|<=H_floor(k/d)<=1+log(k/d). Since x -> (1+log(k/x))^2 is decreasing on (0,k], sum_(d=2)^k (1+log(k/d))^2 <= integral_0^k (1+log(k/x))^2 dx =5k. Cauchy-Schwarz in (1) yields

    |t_k|^2 <= 30 k^3 E_N(v).

Using the Research037 bound D_k <= (H_k+2)/k^2, we obtain

    sum_(k=2)^N D_k t_k^2 <= C_N E_N(v) <= C_N ||v||_w^2,
    C_N=15 N(N+1)(H_N+2).                                      (2)

Thus the normalized Gram matrix of g_k=h_k/sqrt(D_k), 2<=k<=N, has smallest eigenvalue at least 1/C_N. This also holds for the normalized Gram truncated to the first N rows (normalization is by full D_k). This is an explicit lower bound, not a measured eigenvalue or an upper bound on the RH approximation error.

## 3. Finite block descent rate
Let S_N=span(g_2,...,g_N), d_N=dist(r0,S_N). For a residual r=r0-v with v in S_N, write r=p+u, p perpendicular to S_N and u in S_N; ||p||=d_N, F=||u||^2=E-d_N^2. Write u=sum x_k g_k. Equation (2) gives sum x_k^2<=C_N F. By Cauchy-Schwarz applied to F=sum x_k <r,g_k>, we get

    max_(2<=k<=N) |<r,g_k>|^2 >= F / [(N-1) C_N].                (3)

If a certified step lowers E by at least half the largest squared normalized correlation, then

    E_next-d_N^2 <= (1-1/[2(N-1)C_N]) (E-d_N^2).                (4)

Iterate (4) for geometric convergence to the finite-block minimum. No assertion that d_N tends to zero, and constants degrade with N. All finite-dimensional projections here are standard real Hilbert-space facts.

## 4. Global weak greedy convergence to the distance
Let S=closure(span(g_k:k>=2)), d=dist(r0,S). Start r_0=r0. Suppose r_j is a finite residual and a certified update r_(j+1)=r_j-a_j g_(k_j) satisfies E_j-E_(j+1)>=a_j^2 and E_j-E_(j+1)>=theta q_j^2, where q_j=sup_(k>=2)|<r_j,g_k>| and fixed 0<theta<=1. Research037's step t=e/U, a_j=t sqrt(D_k), satisfies the first inequality because D_k<=U and improvement >=e^2/U. A selector certifying e^2/U>=theta q_j^2 satisfies the second.

Then sum a_j^2<=E_0 and sum q_j^2<=E_0/theta. Consequently there is a subsequence j_l -> infinity with sqrt(j_l) q_(j_l)->0; otherwise the harmonic series would force sum q_j^2 to diverge. For any fixed finite p=sum b_k g_k,

    E_j = <r_j,r0-p> + <r_j,p-sum_(i<j)a_i g_(k_i)>
        <= sqrt(E_j)||r0-p|| + q_j (sum |b_k| + sqrt(j E_0)).

Along the subsequence, since E_j decreases to L>=d^2, we get L<=sqrt(L)||r0-p|| for every finite p. Taking the infimum gives L<=sqrt(L)d, hence L=d^2. If q_j=0 at any finite stage, r_j is perpendicular to S and its error is already d^2. This proves convergence to the best possible infinite-space error, not RH. In the anchored Báez-Duarte criterion d=0 is precisely the unresolved step of this project.

## 5. Selection with rigorous infinite-index tail
For a finite residual bounded in absolute value by R, support(h_k) is contained in n>=k. Cauchy-Schwarz and sum_(n>=k)w_n=1/k give

    |<r,g_k>|^2 <= R^2/k.

For each k<=K, enclose B=<r,h_k> and D_k using Research037 intervals. Then lower e^2/U and upper max(|B_lo|,|B_hi|)^2/D_lo enclose the exact squared normalized correlation, where D_lo may be strengthened by the pivot weight 1/[k(k+1)]. The maximum of the finite upper scores and R^2/(K+1) bounds q_j^2. If twice the best lower score is at least this upper bound and the lower score is positive, certify theta=1/2. In exact arbitrary-precision arithmetic this finite search can eventually certify whenever q_j>0: first pick K to suppress the tail, then increase cutoff and arithmetic precision to close the finite intervals. At q_j=0 the search need not terminate; no false stationarity claim. The implementation is budgeted, and imports the fixed 10^18 rounding grid from Research037; it does NOT implement the arbitrary-precision unbounded search or guarantee termination. An exact residual sup is used if its common period is <=4096, otherwise a conservative coefficient bound. Global mode and finite mode are explicitly distinct.

## 6. Executed tests and remaining work
Executed JS library/selfTest function bodies using the exact fetched Research037 library (blob 98a98ee8acdbcf4ff110fcdcff24c2f018732182). 765 exact coefficient inversions and individual bounds, 85 normalized Gram bounds using finite prefix and upper D bounds. Global weak choice for r0 with K=12, M=4096: k=2, lower 0.20903917490343754, upper 0.2110227879232008. Deliberately insufficient budget K=2,M=1 correctly returned unresolved. Four sequential finite-block steps (K=8,M=4096), independently certified against the full infinite error difference using M=20000:
k=2 lower decrease 0.20903917490343754; delta interval [-0.21039376588832615,-0.20994724742003393]
k=3 lower decrease 0.024417413406592762; delta interval [-0.02530496600868168,-0.025005976926102298]
k=4 lower decrease 0.026383048507006637; delta interval [-0.02776480697965248,-0.02729810440622409]
k=6 lower decrease 0.01330365994141872; delta interval [-0.014920362010580827,-0.014371846419349786].
Decimals are rounded for display; decisions use BigInt fractions and outward enclosures. Reproduce: node synthesis/research038.js. The JS bodies were executed, not the Node CLI command. No proof of the zero limit follows from these finite checks. No neural retraining or integration; selector is a mathematical gate for future neural ordering, not a learned ranker. Original neural/model.py still has additive goal scoring. Lean/Lake absent in local shell; algebraic Lean draft not compiled, no formal axiom audit. Graph separates established criteria, human derivations, finite certificates and open obligations. No RH assumption, no external proof premise, no probabilistic independence; no priority or independent peer-review claim. Existing paths untouched.

## 7. Sources and next step
- Báez-Duarte, https://arxiv.org/abs/math/0202141 (integer dilation criterion); discrete reduction and anchor from Research031/037.
- MIT official external report https://math.mit.edu/~drew/shortgrh/ checked 2026-12-10, last updated 2026-11-27 17:27 UTC. It reports successful compact/readable Lean checks (one readable replay incomplete due to memory). Not replayed here; not a premise.
- Clay Mathematics Institute https://www.claymath.org/millennium/riemann-hypothesis/ checked 2026-12-10: Active.
Next: seek a constructive upper bound d_N^2 -> 0 with independent arithmetic estimates, rather than improving the finite convergence rate alone. Implement adaptive arithmetic precision for the global selector and distinguish unresolved from exact stationarity. A bound d_N^2 -> 0 cannot be assumed, since that would assume the target criterion. Independent RH proof incomplete.
