# 연구 051 — 부호 있는 소수 체 결합의 균일 노름 하한

2026-12-23. Independent RH proof: OPEN. Starting HEAD a5103727d591f572a6119d4ee0cfae76975212e1. Read eight recent commits, research050 note, synthesis, graph, ranker, Lean draft and research049 note. Existing files are preserved.

## 1. Human-readable theorem (not kernel-verified)

Use research050 notation, H=l2(w), w_n=1/[n(n+1)], integer m>=2. Let Y,Z be integers with 2<=Y<=Z, 5Z<Y^2. For any finite list of integer cutoffs Y<=y_i<=Z and real coefficients a_i with sum a_i=1 (no sign or total-variation restriction), put

H_m = sum_i a_i G_{m,y_i}, A=sum_i a_i alpha_{y_i},
h(j)=A*j-sum_i a_i C_{y_i}(j),
e=||H_m||_w^2/m=sum_{j>=1} h(j)^2/[j(j+1)].

The last equality follows by the exact block mass formula of research050. Every individual G and finite combination is bounded and in H; all groupings of the squared norm are nonnegative. H_m is in the span of the D_k, k>=m, irrespective of signs.

Let P=pi(4Z)-pi(3Z), the exact number of primes in (3Z,4Z]. Then

e >= max(0, P^2/(32 Z^2/Y + 60 Z) - 2/Y).    (1)

In particular, for any such family as Y->infinity,

liminf e*(log Y)^2/Y >= 1/368.               (2)

This excludes ALL finite signed mixtures with sum 1 confined to this cutoff window, including weights that depend on Y and are arbitrarily large. This is not an exclusion of arbitrary signed combinations with widely separated cutoffs, nor a lower bound for the global Nyman-Beurling distance.

## 2. Direct proof

For ceil(Y/2)<=j<=Y, each C_{y_i}(j)=1, so h(j)=A*j-1. The identity (x-1)^2-(x^2/2-1)=(x-2)^2/2 gives

e_prefix >= (Y/8) A^2-2/Y.

Indeed j/(j+1)>=1/2, there are at least Y/2 integers, and the weight sum is at most 1/ceil(Y/2)<=2/Y.

For j<Y^2, a composite integer has a prime factor <=Y, hence the only survivors in C_{y_i}(j) are 1 and primes >y_i. In particular, when Z<=j<Y^2, C_{y_i}(j)=1+pi(j)-pi(y_i). For j=2Z,...,3Z-1, the paired index j+2Z lies in [4Z,5Z), both below Y^2, and

h(j+2Z)-h(j)=2Z A-[pi(j+2Z)-pi(j)].

The bracket is >=P. Put U=|A|, V=max(0,P-2Z U). The absolute pair difference is >=V. Each of the two weights is >=1/(30 Z^2); x^2+y^2 >= (x-y)^2/2. There are Z disjoint pairs, also disjoint from the prefix. Thus

e_pairs >= V^2/(60 Z).
e+2/Y >= (Y/8) U^2+V^2/(60 Z).

Since P<=2Z U+V, weighted Cauchy-Schwarz gives

P^2 <= (32 Z^2/Y+60 Z)*[(Y/8)U^2+V^2/(60 Z)].

This proves (1). When A=0 it also gives the stronger e>=P^2/(60 Z) directly from the pair block.

No prime asymptotic is needed for (1). For (2) use the unconditional classical prime number theorem pi(x)~x/log x, giving P/Z~1/log Z as Z->infinity. As Y<=Z<Y^2/5, denominator <=92 Z^2/Y, and log Z<=2 log Y, so the stated liminf follows. No RH-dependent error estimate is used. In particular the norms diverge. A pointwise limit, even if obtained by exact density cancellation, cannot be a bounded weak approximation. No new assertion about the truth of RH follows.

## 3. Explicit failure of density cancellation

For two distinct densities alpha_Y>alpha_Z choose a_Y=-alpha_Z/(alpha_Y-alpha_Z), a_Z=alpha_Y/(alpha_Y-alpha_Z). The weights sum to 1 and A=0 exactly; hence h(j)=-1 for each fixed j eventually as Y grows. But the prime-window pair term still diverges under the above assumptions. Thus neither allowing negative weights nor canceling the linear density term suffices in this class.

## 4. Actual tests, graph and ranking

synthesis/research051.js: directly executed JS function, BigInt exact fractions. Results: 12426 rough-count identities, 5810 pair identities, 1575 prefix identities/bounds, 56 tail bounds, 56 combined bounds, 8 exact density cancellations, 5 invalid-input/graph rejections = 19936. Eight cutoff pairs, seven rational weight patterns each, including coefficients of magnitude one million and exact cancellation. No Node CLI or remote code replay was performed. Finite tests do not prove the infinite theorem.

synthesis/research051_crosscheck.py: executed Python 3.13.5 CLI independently, using Fraction, gcd against actual primorials for survivor counts, and independent trial division/sieve for primes. 532 exact checks passed, including five cancellation cases and the four large-window certificates. Executed local git blob ee14f354d2066866b3a4399fca049693e2d9d474 matches fetched remote blob. Combined recorded checks: 20468. No full infinite norm evaluated numerically.

For Z=2Y, e lower values rounded DOWN to six decimals: Y=100 P=30 0.016290; Y=1000 P=224 0.200322; Y=10000 P=1780 1.277380; Y=100000 P=14853 8.895609. These certify the full norm from below; not its exact value. For exact cancellation, selected disjoint block partial energies e at Y=32,64,128 and Z=2Y, rounded down: 1.585060, 3.323930, 8.350673. They are examples, not the proof of divergence.

Graph: 13 nodes, 12 edges, no eligible verified premises. Three new training records distinguish negative route, invalid inference and open wide-window route. The exported exact certificate is a candidate prefilter for a norm-squared budget B: if m*lower>B, reject this entire cutoff window, else inconclusive. No change to the existing neural ranker or actual retraining, no claim of improved ranking performance. Prior study 050's small evaluation does not justify a fresh training run on the same data.

## 5. Lean, audit and environment

Lean draft contains three scalar inequalities only, no sorry or custom axioms in the authored source. Lean/lake/elan absent, root lean-toolchain and ci.yml not found; direct git ls-remote failed DNS. Connected GitHub reads and writes worked. No Lean build, kernel validation, formal axiom audit, CI or independent peer review executed. No permission enlargement or paid execution. Unconditional PNT and standard arithmetic/real inequalities are the only substantive mathematical inputs beyond definitions and research050 finite identities. Novelty relative to literature not established. RH and external AI proofs not used. Audit: no infinite rearrangement of signed series, no assuming bounded weights, no limit interchange of stationary residual pairing. The condition 5Z<Y^2 is essential to the stated argument; beyond it rough composites can enter. Does not rule out a general alternative basis or a much wider cutoff combination.

Reproduction (Python CLI was actually run, JS CLI not):
node synthesis/research051.js
python synthesis/research051_crosscheck.py

## 6. Sources and next decision

- https://dlmf.nist.gov/27.2.E3 (unconditional prime number theorem).
- https://arxiv.org/abs/math/0202141 (Baez-Duarte integer criterion).
- https://leanprover-community.github.io/blog/posts/riemann-hypothesis/ (Nov 21 Lean FRO/Mathlib certification, rechecked Dec 23).
- https://math.mit.edu/~drew/shortgrh/ (Nov 27 checks of external RH/GRH shortened editions, rechecked Dec 23).
- https://www.claymath.org/millennium/riemann-hypothesis/ (Active, checked Dec 23).

External proof verification remains separate from this project. No independent complete RH proof obtained.

Next: investigate windows extending beyond Y^2/5, where composites with all prime factors >Y must be accounted for, or abandon prime-cutoff mixtures in favor of other controlled basis functions. A uniform norm bound plus the required nonzero pointwise step limit remains open. Avoid repeatedly optimizing signed weights within the excluded windows.
