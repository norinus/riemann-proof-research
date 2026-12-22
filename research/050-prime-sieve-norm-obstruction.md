# 연구 050 — 유한 소수 체의 힐베르트 노름 발산 장애

2026-12-22. Independent RH proof: OPEN.
Starting HEAD fa397b95bdd7c8e36ec50942610867e104069532. Read eight recent commits, latest commit diff, research049 note, synthesis, dependency graph, Lean draft and ranking code, and research048 training data (40 rows). No pre-existing file edited. Goal: audit whether the stationary equations of research049 allow removal of the l1 assumption via a weak-limit argument.

## 1. Main lemma (human derivation; not Lean verified)

Work in H=l2(w), w_n=1/[n(n+1)], on n>=1. Write g_k(n)=n mod k and D_k=g_{k+1}-g_k. Fix integer m>=2; for integer Y>=2 define M=product of primes <=Y, a_Y=product_{p<=Y}(1-1/p), and

G_{m,Y}(n)=sum_{d|M} (mu(d)/d) (g_{dm}(n)-g_m(n)).

All sums defining G are finite. The coefficient sum in the original g basis is zero, so G belongs to the finite linear span of D_k for k>=m: each g_{dm}-g_m telescopes. In particular <r,G>=0 for any r in H orthogonal to D_k for k>=m.

Let C_Y(j)=number of 1<=k<=j with gcd(k,M)=1, with C_Y(0)=0. Then EXACTLY
G_{m,Y}(n)=m*(a_Y*floor(n/m)-C_Y(floor(n/m))).
Proof: g_{dm}(n)=n-dm*floor(n/(dm)); finite inclusion-exclusion gives sum_{d|M}mu(d)*floor(j/d)=C_Y(j); sum mu(d)/d=a_Y. Subtracting a_Y*g_m yields the formula. No infinite interchange used.

For fixed n, when Y>=floor(n/m), C_Y(floor(n/m)) is 1 if n>=m and 0 otherwise. The reciprocal of a_Y is the sum of 1/k over integers with all prime factors <=Y and hence at least sum_{k<=Y}1/k. Therefore a_Y ->0. Pointwise G_{m,Y}(n) -> -m*1_{n>=m}, a vector of H with norm squared m.

Using the block mass sum_{n=mj}^{m(j+1)-1} w_n=1/[m*j*(j+1)] for j>=1 gives another EXACT identity:
||G_{m,Y}||_w^2 = m*sum_{j>=1} (a_Y*j-C_Y(j))^2/[j*(j+1)].
The sum is finite in value for each fixed Y because G is a finite combination of bounded periodic remainders; grouping is justified by nonnegativity.

## 2. Elementary norm divergence (no prime number theorem or Mertens theorem needed)

For Y>=3, a_Y=(1/3)*product_{5<=p<=Y}(1-1/p). Since -log(1-1/p)<=1/(p-1), and each p>=5 is in one of the two residue classes 1 or 5 modulo 6,
sum_{5<=p<=Y}1/(p-1) <= 1/4 + (1/3)*H_floor(Y/6) <= 7/12+(1/3)*log Y.
Here H_0=0, and H_j<=1+log j for j>=1. For the class 6j+5, j=0 gives 1/4, and j>=1 gives 1/(6j+4)<=1/(6j); for 6j+1, j>=1 gives 1/(6j). Thus
a_Y >= (1/3)*exp(-7/12)*Y^(-1/3) >= 1/(6*Y^(1/3)).
The last step follows from log 2>=2/3>7/12 (integrate 1/x on [1,2] using convexity).

For integer Y>=125, a_Y*Y>=4. For ceil(Y/2)<=j<Y, C_Y(j)=1 and a_Y*j>=2. Hence (a_Y*j-1)^2 >= a_Y^2*j^2/4, and j/(j+1)>=1/2. There are floor(Y/2)>=Y/3 such j. Consequently
||G_{m,Y}||_w^2 >= m*Y*a_Y^2/24 >= m*Y^(1/3)/864 -> infinity.
This is a lower bound for the whole norm, not a finite numerical extrapolation. A stronger rate may follow from known Mertens estimates but is not needed.

## 3. Consequence and limit audit

The proposed unregularized finite-prime approximation cannot converge strongly or weakly in H, since weakly convergent sequences are norm bounded. Normalizing by its H norm gives norm 1, pointwise limit 0, and weak limit 0 by finite-support density and the uniform bound. Thus normalization cannot recover the nonzero step as a weak limit.

For a stationary r, <r,G>=0 does NOT justify <r,-m*1_{n>=m}>=0 by pointwise convergence alone. A valid bound on the pairing tail or another sequence with controlled norms is needed. This does NOT prove that the stationary residual is nonzero, does not refute research049's conditional l1 theorem, and is not an RH counterexample. It specifically excludes this unjustified Hilbert-space limiting argument.

The prior sufficient condition S_* in l1 is still OPEN. RH is not used in any of these derivations. The known integer Nyman-Beurling criterion is a reference, not a solution. No claim of literature novelty or independent peer review.

## 4. Executed tests and implementations

synthesis/research050.js: actual function execution using exact BigInt rational arithmetic:
3150 discrepancy identities, 3150 jump identities, 21 zero-sum coefficient checks, 420 block-mass checks, 12 elementary product bound checks, 5 finite-block lower checks, 4 invalid input / graph rejection checks = 6762. Graph 13 nodes, 15 edges, no verified eligible premises. data/research050-dependencies.json stores exact fractions and negative examples (invalid pointwise-to-weak inference and invalid normalization inference).
synthesis/research050_crosscheck.py: actual Python 3.13.5 CLI execution, independent Fraction and gcd implementation, 25 exact checks. Local git blob SHA 95eda53b21b39dfde91d0b736c4dde6bec5c375f matches retrieved remote blob. For m=2, lower bounds from the block ceil(Y/2)<=j<Y, rounded down to 6 decimals, are Y=125:1.318394, 216:2.018227, 343:2.857944, 512:3.824662, 1000:6.323971. These are finite-block contributions, NOT full norms or proof of divergence by sampling.
All added code and data files read back and matched to authored content. JS function execution was performed, not Node CLI or a remote replay. Rank script comment subsequently clarified that the overlap check concerns B only; executable code unchanged. Finite exact tests are not a kernel proof.

## 5. Ranking improvement and failure audit

neural/research050_rank.js computes a coarse interval for B=<r,D_m> and an upper bound U on ||D_m||^2 using N=1024, grid 2^40 and a certified tail. With normalized q, r=1+sum q_k frac(n/k), so |r|<=1+sum_{k>=2}|q_k|=R; |D_m|<=m. The omitted absolute B tail is <=R*m/(N+1), and the omitted D-square tail <=m^2/(N+1). Signed integer floor/ceil enclosures are used. If the B interval avoids 0, signed nearer endpoint b certifies t=b/U and decrease >=b^2/U; otherwise coarse score is zero. No fine label is used in the coarse score or input features. 27/40 rows receive positive coarse certificates; 13 remain inconclusive, not negative. All 40 B intervals overlap their stored fine intervals; this checks B only, not D or global validity.

Reused stored high precision certified drops as retrospective evaluation labels. Added prefix-based features for the MLP. Four coefficient-family-disjoint folds, 160 epochs each, actual total 640. For each of five cases, compare first certified stored row among top three ranked by ascending m, coarse rational score, or MLP. Coarse: 1 win, 4 ties, 0 losses; matches best stored certified row in each of these five cases. MLP: 1 win, 3 ties, 1 loss. Exact-prefix-4 case: coarse/MLP choose m=6 (stored drop 0.013671393796392671) vs baseline m=5 (0.00025577248737227213). Positive-mean case MLP chooses m=4 (0.04382919036321655) vs baseline/coarse m=2 (0.20992860040665753). All rows undergo screening, so comparisons are NOT compute-budget matched. No live update performed, no large-data generalization, no proven theorem-search improvement; existing theorem ranker unmodified. Recommend further cost-matched testing, not replacing the default based on these five cases. Results stored in data/research050-rank-results.json.

## 6. Lean and environment

lean/Research050.lean contains two scalar polynomial lemmas and #print axioms commands only, without asserted axioms or sorry. Local lean/lake/elan absent; root lean-toolchain and lakefile.toml returned 404; direct git ls-remote failed DNS, but authenticated GitHub read/write worked. Node v22.16.0 and Python 3.13.5 available. Lean compile, actual axiom audit, CI, independent proof checker and full formalization NOT executed. No paid CI, permission escalation or destructive actions performed.

Reproduction commands (JS CLI commands provided but not run here):
node synthesis/research050.js
python synthesis/research050_crosscheck.py
node neural/research050_rank.js

## 7. Sources and next decision

- https://arxiv.org/abs/math/0202141 (Baez-Duarte, strengthened integer criterion).
- https://leanprover-community.github.io/blog/posts/riemann-hypothesis/ (joint Lean FRO/Mathlib Initiative statement 2026-11-21 certifying external RH statement and proof, official source).
- https://math.mit.edu/~drew/shortgrh/ (external RH/Dirichlet GRH verification, last update Nov 27; checks of both shortened editions).
- https://math.mit.edu/~drew/alpoge-anon-claude/index.html (Dec 16 update, separate collection of 41 Dec 7 announced statements; do not conflate with direct RH proof checks).
- https://www.claymath.org/news/millennium-prize-problems-update/ (Dec 4 official statement, human understanding).
- https://www.claymath.org/millennium/riemann-hypothesis/ (Active, checked 2026-12-22).

External proof status and independent project status remain separate. None of the external AI proof results is used as a premise.

Next: investigate cutoff-dependent signed averaging or other regularization of the sieve vectors, controlling weighted norm or directly controlling the stationary residual pairing. Any uniform norm bound with the same nonzero pointwise limit would justify a weak-limit argument, and must be proved without assuming RH. Alternatively pursue a different analytic argument for the l1 condition or sufficient cancellation. Do not repeat the unbounded sieve approximation or claim that pointwise convergence suffices. Full independent proof OPEN.
