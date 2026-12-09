# Research 037 — prefix-preserving adjacent-modulus corrections and certified descent
2026-12-09. Independent RH proof incomplete. Starting HEAD 494c3c21bdb862ae3c42bf94e2762546b4741834. Read eight recent commits, Research036 note/code/graph/Lean, neural/model.py, and related Research022/026-followup/031 notes. Instead of another restricted-family obstruction, construct unconditional local upper certificates for the actual infinite weighted error. No new mathematical axiom, no RH premise.

## 1. Basis change with no loss of the zero-infimum criterion

Let f_k(n)=(n mod k)/k, k>=2, w_n=1/[n(n+1)], r(n)=1-sum c_k f_k(n), E(r)=sum w_n r(n)^2. Coefficients are finite real families. Define

    h_k(n)=f_k(n)-(k+1)/k*f_(k+1)(n)
          =[(n mod k)-(n mod (k+1))]/k.

For every k>=2, h_k(n)=0 for 1<=n<k, h_k(k)=-1, and |h_k(n)|<=1 everywhere (the two residues lie in [0,k-1] and [0,k]). A correction r -> r-t h_k preserves every earlier residual exactly. The original coefficient changes are c_k += t, c_(k+1) -= (k+1)t/k.

The family f_2,h_2,...,h_K spans f_2,...,f_(K+1): recursively f_(k+1)=k/(k+1)*(f_k-h_k). In the affine space of approximants with value 1 at n=1, the f_2 coefficient is exactly 2 since h_k(1)=0. The condition r(1)=0 is harmless for the zero-infimum question. For any approximant change it by adding 2r(1)f_2; the new residual is zero at 1, and by the weighted triangle inequality its norm is at most sqrt(E)+|r(1)| <= (1+sqrt(2))*sqrt(E), since |2f_2|<=1 and w_1=1/2. Thus the anchored infimum is zero iff the unrestricted infimum is zero. Combined with the established Baez-Duarte criterion and Research031's discrete reduction, this gives an equivalent constructive search space, not a proof of RH.

## 2. Sharp order of the cost of one adjacent correction

Put D_k=sum w_n h_k(n)^2, H_k=sum_{q=1}^k 1/q. Then

    (H_k - 2 + 2H_k/k)/(k+1)^2 <= D_k <= (H_k+2)/k^2.      (1)
    D_k ~ log(k)/k^2.

Proof: h vanishes below k. Write n=qk+s, 1<=q<=k and 0<=s<k. For n<k(k+1), its numerator is q-k-1 if s<q, and q otherwise, by Euclidean division by k+1. In each block there are q exceptional points and k-q regular points. Since n>=qk and |h|<=1, the exceptional weighted sum is at most 1/(q k^2). The regular weighted sum is at most k*(q/k)^2/(qk)^2=1/k^3. Summing q=1..k costs at most (H_k+1)/k^2. All remaining points n>=k(k+1) contribute at most 1/[k(k+1)] by telescoping; this proves the upper bound.

On the q exceptional points, |h|=1-(q-1)/k and n+1<=q(k+1). Their contribution is at least [1-(q-1)/k]^2/[q(k+1)^2]. Use (1-u)^2>=1-2u and sum over q. This gives the lower bound in (1), hence the stated asymptotic using H_k=log k+O(1). This proof uses no analytic number-theoretic estimates.

For comparison, the original single f_k has squared norm of order 1/k: the upper bound follows from f_k(n)=n/k below k and |f_k|<=1 afterwards, while the block k/2<=n<k gives a constant times 1/k as a lower bound. Thus adjacent differences cost much less for a unit local pivot. This does not bound the cost of many correlated corrections.

## 3. An unconditional constructive descent certificate

For a current residual set B=sum w_n r(n)h_k(n), D=D_k>0. All sums converge absolutely because finite coefficient families give bounded r and h. Direct expansion gives

    E(r-t h_k) = E(r)-2tB+t^2 D.                         (2)

Compute rational intervals [B_lo,B_hi], [D_lo,D_hi] by finite sums through M. If |r(n)|<=R, the absolute cross-tail is <=R/(M+1), the norm-tail is in [0,1/(M+1)], by sum_{n>M}w_n=1/(M+1). Intersect the D interval with (1). The implementation uses exact BigInt directed rounding on a 10^18 grid for each summand; no floating-point arithmetic in comparisons or certificates.

Let e be B_lo if B_lo>0, B_hi if B_hi<0, and 0 otherwise. U=D_hi is strictly positive. With t=e/U, B and e have the same sign and |B|>=|e| (or t=0). Hence (2) implies

    E(r-t h_k) <= E(r)-e^2/U.                            (3)

This is a certificate for the entire infinite sum, not merely improvement on the training prefix. If the cross interval contains zero, the implementation returns no step, not a claim of optimality. Increasing M and precision may resolve a small nonzero cross term. The exact ideal step is B/D; (3) works without knowing B or D exactly.

## 4. A certified failure of forced local exactness, and a constructive alternative

Use r=1-2f_2 (zero on odds, one on evens), so E(r)=1-log 2 by the alternating harmonic series. For k=10, forcing r_new(10)=0 requires t=-1, preserving n<10. But the independent direct interval computation through M=40000 (including a bound on the full tail of the energy difference) gives

    0.0002543462038901 < E(r+h_10)-E(r) < 0.0005043399540828.

Thus exact fitting at one new pivot can increase the true infinite error. In contrast a certified step based on M=4096 gives t approximately -0.4641166842 and a guaranteed E decrease of approximately 0.0047454391 (decimal rounded, exact rational certificate in code). Direct independent interval computation through M=20000 encloses the actual energy change between approximately -0.0053559978 and -0.0051488209. For direct changes use |t^2 h^2-2trh|<=t^2+2|t|R, and directed rounding for finite sums. No numerical value is used as an infinite-limit proof.

Six independent test cases, all starting from the same r=1-2f_2 (not sequential training):
k=2,4,6,8,10,12; certified minimum decreases approximately 0.2090391749, 0.0432053407, 0.0165702567, 0.0082591796, 0.0047454391, 0.0029747262 respectively. In each case an independent longer-cutoff direct difference interval is strictly negative. The k=10 forced pivot is separately certified positive.

## 5. Actual validation, knowledge graph and unresolved obligations

Executed the JS library and selfTest function bodies in the JavaScript runtime, then saved those same bodies and verified the remote file content matched byte for byte. Counts: 300 prefix zero checks, 24 pivot checks, 5524 block identities, 24 norm-interval consistency checks, six certified descent cases and one forced-pivot failure certificate. The norm interval checks are finite consistency checks; the bound itself is proved in section 2. Reproduce: node synthesis/research037.js. The Node CLI command itself was not executed in this run; the equivalent JS function bodies were. Graph 14 nodes, 19 edges: uniqueness, missing dependency, cycles, direct open-premise leakage checks executed. Local positive and negative training labels added. No neural retraining or production pipeline integration. The original neural/model.py still has the additive linear goal-score architecture; the separate improved ranker from Research029 is not automatically selected here. Deterministic certificate (3) should gate neural ranking and prevent high-scoring but energy-increasing steps; this is a research design choice, not an implemented neural integration.

Lean and Lake not present in local execution environment. lean/Research037.lean is an uncompiled algebraic fragment for the positive-sign case of (3); no analytic formalization or formal axiom audit claimed. No independent peer review or literature priority claim. No use of RH, external proof, probabilistic prime independence, or unproved uniform estimates. All new paths only; no secrets.

Open: prove a global sequence of anchored corrections for which E tends to zero. Even a strictly decreasing sequence may converge to a positive limit; the individual h_k norm bounds do not control their cross-correlations. A useful sufficient route would be certified relative improvements delta_j>=eta_j E_j with 0<=eta_j<=1 and sum eta_j diverging. Neither that bound nor the needed cross-correlation control is established. Next: construct a finite-dimensional Gram/dual certificate for the anchored basis, then seek a quantitative unconditional bound on the growing-dimensional optimum and account for the infinite tail. Distinguish convergence to a finite-dimensional optimum from convergence to zero. Previous Research026-followup already notes the exact Mobius prefix sequence's full L2 nonconvergence; do not revive it as a global proof.

## Sources
- Baez-Duarte integer dilation criterion, https://arxiv.org/abs/math/0202141 (2002), plus Research031 discrete reduction.
- External official verification report https://math.mit.edu/~drew/shortgrh/ checked 2026-12-09: last updated 2026-11-27 17:27 UTC; reports compact external Lean proof and independent checker success. No local replay; not a premise.
- Clay Mathematics Institute https://www.claymath.org/millennium/riemann-hypothesis/ checked 2026-12-09: status Active.
Independent project proof remains incomplete.
