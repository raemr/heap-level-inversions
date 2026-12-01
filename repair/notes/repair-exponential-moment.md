# Exponential growth of the bad-unit exponential moment

Status: computer-assisted proof with integer interval certificates below;
author proof, adversarially reviewed in AI [pass 16](../../reviews/2026-11-11-pass-16-6a368c4.md),
which reproduced both certificate constants and found no gap. That reviewer is a
model instance, not an external human referee. This note is not itself a review pass. It does not assert novelty or an algorithm-independent time lower
bound. The probabilistic limit arguments in Sections 3-4 require review in
addition to the arithmetic certificate.

For a uniform heap on the perfect binary tree of height h, let n=2^(h+1)-1.
Index transport colors by height above the leaves. Put

    beta_h = sum_(j>=i+2) (A_ji-A_ij)_+.

This beta is P1's number of bad units after reciprocal cancellation, not the
linear coefficient in the inversion mean. We prove

    liminf_(h->infinity) n^-1 log E[2^beta_h] > 0.000018.

In particular E[2^beta_h] >= exp(0.00001 n) for all sufficiently large h.
No explicit starting height is asserted. Bounded first moments of beta_h and
of the repair excess are compatible with this result.

## 1. Change of measure

Under the usual clock law P_h, a vertex of height s has independent waiting
time Exp(lambda_s), lambda_s=2^(s+1)-1, added to its parent's occupation time.
Ordering occupation times generates a uniform heap. Write p_s=2^(-s-1).

Define a new law Q_h top-down, changing only heights s=3 and s=5. Conditional
on parent time v, replace the original child-time density by

    w_s(t) lambda_s exp(-lambda_s(t-v)) 1_(t>=v) / Z_s(v).

The exact parameters (the displayed decimals are terminating rationals) are

| s | a_s | b_s | rho_s |
|---|---|---|---|
| 3 | 0.015748 | 0.031749 | 3/5 |
| 5 | 0.064539 | 0.133531 | 3/2 |

Here w_s(t)=rho_s on [a_s,b_s] and 1 elsewhere. All other conditional laws
are unchanged. Let

    P_s(v) = exp(-lambda_s max(a_s-v,0))
             - exp(-lambda_s(b_s-v)),                 v<b_s,
             0,                                       v>=b_s;
    Z_s(v) = 1+(rho_s-1) P_s(v).

Every kernel is normalized and strictly positive on its original support.
Thus Q_h is absolutely continuous with respect to P_h. Its log likelihood
ratio is the sum over changed vertices of log w_s(T_v)-log Z_s(T_parent).
The conditional relative entropy is

    k_s(v) = rho_s P_s(v) log(rho_s)/Z_s(v) - log Z_s(v).

It is bounded, nonnegative and continuous as a function of v.

Put X_h=A_53-A_35. Since beta_h>=X_h, Jensen's inequality gives, at every h,

    log E_(P_h) exp((log 2) beta_h)
      >= (log 2) E_(Q_h) X_h - KL(Q_h || P_h).       (1)

We use clock-space relative entropy. No equality with the smaller entropy
of the induced heap distributions is needed.

## 2. Limiting marginals and computable formulas

Let F_s be the original infinite-path CDF of sum_(ell>=s) Exp(lambda_ell),
and let H_s be the limiting CDF under Q. For s>=6, H_s=F_s.
For the two changed heights the conditional survival from v to t equals

    exp(-lambda_s(t-v)) Z_s(t)/Z_s(v),  t>=v.

Consequently the calendar-time hazard is

    b_s(t)=lambda_s w_s(t)/Z_s(t).

At unchanged heights b_s=lambda_s. All hazards are positive and bounded;
in particular b_5<=3 lambda_5/2. The marginal equations, a.e. in t, are

    H_s'(t)=b_s(t)(H_(s+1)(t)-H_s(t)),
    H_s(0)=0,                                      s=5,...,0.     (2)

They determine the limiting law from the input H_6=F_6. The finite-h input
F_(6,h) converges uniformly to F_6. Scalar comparison in (2) propagates the
same uniform CDF error through each lower height. This proves finite-height
marginal convergence as well as the formulas above.

The limiting fraction of all vertices occupied at t is

    G(t)=1-exp(-t)+sum_(s=0)^5 p_s(H_s(t)-F_s(t)).    (3)

The unmodified mixture is exactly 1-exp(-t), by the forest clock race.
G is continuous and strictly increasing from 0 to 1: its leaf component has
positive density on (0,infinity). Let t_k be its unique 2^-k quantile.
Section 3 justifies using these quantiles for rank blocks. Then

    r = lim E_(Q_h) X_h/n
      = [H_5(t_3)-H_5(t_4)]/64
        -[H_3(t_5)-H_3(t_6)]/16,                   (4)
    d = lim KL(Q_h||P_h)/n
      = (1/16) integral k_3(v) dH_4(v)
        +(1/64) integral k_5(v) dF_6(v).             (5)

For (5), sum conditional relative entropies over the 2^(h-s) vertices of
each changed height. Marginal convergence and bounded continuity of k_s
justify the limit. Independence between the summands is not assumed.

## 3. Empirical occupation counts and random rank boundaries

Here is the law of large numbers required by (4). It cannot be replaced by
merely computing marginal CDFs.

Cut the tree into subtrees of fixed height L>6 and set each block-root's
parent time to zero. Use the Q kernels within each block. These block
processes are independent and identically distributed. In the actual tree
the omitted parent delay V is a sum of unmodified clocks above height L,
with E V<=2^-L. Above height 5, use the same internal waiting times in the
actual and truncated block; the occupation times differ by V.

For a height s>=6 vertex, the probability that a fixed-time indicator differs
is at most lambda_s E V, by the path density bound. At height 5, conditional
laws starting at v and v+V are truncations of the same measure
w_5(t)lambda_5 exp(-lambda_5 t)dt. Their total variation distance is the
probability of occupation in [v,v+V) under the earlier-starting law, at most
(3 lambda_5/2)V. Couple these two times maximally. Whenever they agree, all
descendant times can be made equal using the same conditional randomness.
Thus every fixed-height indicator below height 5 differs with probability
at most (3 lambda_5/2)E V. These couplings can be performed for all height-5
vertices conditional on their parents; no independence of the parent delays
is needed for the expectation bound.

For any fixed s and time t, the normalized level count therefore differs in
L1 from its independent-block approximation by O_s(2^-L). For fixed L the
variance of the normalized block sum is O(2^L/n). First let h grow, then L:

    n^-1 #{height-s vertices with T<=t} -> p_s H_s(t)

in probability and L1. To sum over all heights, first retain s<=J; the
remaining vertex fraction is at most 2^-J. This gives convergence of the
global empirical CDF to G at every fixed t.

Let k_(h,s)=2^(h-s+1)-1. Its fraction of n tends to 2^-s. Monotonicity and
strict increase of G show that the k_(h,s)-th occupation time converges in
probability to t_s. Applying the level-count limits at t_s-epsilon and
t_s+epsilon, then continuity, proves convergence of the level counts at
these random boundaries. In particular A_53/n and A_35/n have the limits
in (4). They are bounded, so convergence also holds in expectation.
This completes the probabilistic justification of (4)-(5).

## 4. Certified inequalities and conclusion

The script certifies the following deliberately rounded bounds:

    r > 0.0002854,       d < 0.0001790,
    (log 2) r-d > 0.000018.                         (6)

Together (1), (4), (5), and (6) prove the theorem. The quantile brackets used
in both certificate runs are

| k | lower t_k | upper t_k |
|---|---|---|
| 3 | 0.13509 | 0.13512 |
| 4 | 0.06612 | 0.06615 |
| 5 | 0.03251 | 0.03254 |
| 6 | 0.01578 | 0.01581 |

The limiting quantiles under Q are recalculated using (3); they are not
silently left at the P quantiles -log(1-2^-k).

## 5. Why the numerical enclosures are rigorous

All decisions use integer intervals with scale 2^bits. Signed products,
divisions and additions round outwards. Exponentials use adjacent alternating
Taylor sums of orders 41 and 42 after reducing the argument to [0,1/8],
then outward squaring. If x>=bits, 0<=exp(-x)<=2^-bits follows from e>2.
Logarithms use the atanh series through z^83, |z|<=1/3; the remaining bound
2|z|^85/[85(1-z^2)] is less than 2^-112. These are arithmetic error bounds,
not an assumption that floating-point library calls round correctly.

For the original paths truncated at L, exact rational survival coefficients
give F_(s,L). The omitted independent sum has mean <=2^-L and the retained
path density is <=lambda_s, so

    F_(s,L)(t)-lambda_s 2^-L <= F_s(t) <= F_(s,L)(t).

The certificate uses this interval for the input F_6 and for all original
CDFs in (3). The ODE step does not invoke an uncertified numerical solver.
On each mesh cell, the two changed hazards are monotone; all window endpoints
are mesh points. Endpoint intervals bound each hazard throughout that cell.
In the scalar equation y'=b(t)(P(t)-y), monotonicity of the parent CDF bounds
P throughout the cell by its lower start value and upper end value. Updating
the lower bound with the old parent lower bound, and the upper bound top-down
with the new parent upper bound, encloses the exact solution. The transition
1-exp(-b*step) is enclosed by its second/third alternating Taylor sums.
When the parent-minus-child bound is negative the code reverses which
transition endpoint is used, preserving outward enclosure.

For entropy, write k(p)=rho p log(rho)/(1+(rho-1)p)-log(1+(rho-1)p).
Its derivative has just one zero, at
z*=rho log(rho)/(rho-1), p*=(z*-1)/(rho-1), and its value there is
z*-1-log(z*). On an entropy mesh interval the probability P_s(v) is monotone
(the mesh splits at a_s). Endpoint values and this stationary value bound
k_s throughout the interval. Integrate the resulting upper step function
against the parent CDF. Summation by parts uses CDF upper or lower endpoints
according to each coefficient's sign; it avoids accumulating one CDF-width
error per bin. The integral is zero above b_s.

The raw integer endpoints and scale are recorded in the result files.
Decimal display fields are informational and are never used for assertions.

## 6. Reproduction and scope

Python 3.10+, standard library only, from the repository root:

```sh
python3 -m repair.repair_exponential_moment --verify
python3 -m repair.repair_exponential_moment --verify --fine
```

The commands reproduce `results/repair-exponential-moment.json` and
`results/repair-exponential-moment-fine.json`, respectively, and write nothing
by default. The settings are (bits,step,L)=(96,1/2000000,40) and
(112,1/4000000,44). Primitive functions are additionally compared with
100-digit Decimal calculations as diagnostics; those comparisons are not
the justification for interval containment. There is no Monte Carlo in the
certificate. These are author reproduction checks, not a new ledger pass.

P1 Section 2's exact cycle characterization survives. Its shared-capacity
algorithmic issues are separate. An algorithm that actually enumerates all
2^beta subsets has exponential expected enumeration cost. An upper runtime
bound containing 2^beta alone does not establish a runtime lower bound for
an implementation that avoids that enumeration. This result rules out the
proposed uniform exponential-moment argument, not every fast exact repair
algorithm or algorithms that exploit multiplicities.
