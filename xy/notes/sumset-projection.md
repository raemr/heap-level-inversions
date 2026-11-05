# Input-dependent sumset rank prediction

Status: Proved distributional predictor bounds under stated iid laws; no general sorting lower bound.

## Outcome and scope

For two **independent iid samples** of n observations each, subtracting the
first-order sample fluctuations from the empirical convolution leaves a
uniform expected CDF error O(1/n). Equivalently, the corrected rank predictor
has expected maximum error O(n) over all thresholds. For uniform [0,1]
inputs, all n^2 corrected predictions can be evaluated in O(n^2) arithmetic
operations, with at most 4n^2 scanning-pointer advances.

This is a distributional rank-prediction result. It does **not** give an
O(n^2) worst-case sorting algorithm, and its generic prediction-repair bound
is still O(n^2 log n). The predictor uses known population distributions;
it is not a distribution-free algorithm on arbitrary deterministic inputs.
The projection and symmetrization techniques are classical. No novelty is
claimed for these probability bounds; the contribution to this repository
is a self-contained derivation, explicit constants, a batch implementation,
and exact checks identifying what this route does and does not achieve.

## 1. The n^2 sums are not n^2 independent samples

Let X_1,...,X_n be iid P, Y_1,...,Y_n iid Q, with the two samples independent.
Write F_P,F_Q for their population CDFs and F for the CDF of X+Y. Let

    F_n(t) = n^(-2) sum_ij 1{X_i+Y_j<=t}.

All n^2 terms reuse just 2n independent observations. Applying an iid
empirical-CDF inequality with sample size n^2 is therefore invalid.

At a fixed threshold t define p=F(t),

    a(x)=F_Q(t-x)-p,   b(y)=F_P(t-y)-p,
    h0(x,y)=1{x+y<=t}-p-a(x)-b(y).

Both conditional expectations of h0 vanish. Consequently

    F_n(t)-p = n^(-1) sum_i a(X_i) + n^(-1) sum_j b(Y_j)
               + n^(-2) sum_ij h0(X_i,Y_j),

and the three terms are orthogonal in L2. Distinct h0 summands are
uncorrelated even if they share one endpoint, by conditioning on that
endpoint. If A=E[a(X)^2], B=E[b(Y)^2], C=E[h0(X,Y)^2], then exactly

    Var(F_n(t)) = (A+B)/n + C/n^2,
    C = p(1-p)-A-B.

Define the sample-dependent predictor

    H_n(t) = n^(-1) sum_i F_Q(t-X_i)
             + n^(-1) sum_j F_P(t-Y_j) - F(t).

Then F_n-H_n is precisely the last, degenerate term and

    E[(F_n(t)-H_n(t))^2] = C/n^2.

### Optimality within all additive axis predictors

This projection is optimal in a larger class than linear combinations of
individual observations. Allow an arbitrary square-integrable predictor

    T(t)=constant+A_t(X_1,...,X_n)+B_t(Y_1,...,Y_n),

where each function may use its entire input axis nonlinearly. Since
E[F_n-H_n | X_1,...,X_n]=E[F_n-H_n | Y_1,...,Y_n]=0, the residual is
orthogonal to H_n-T. Thus exactly

    E[(F_n-T)^2] = C/n^2 + E[(H_n-T)^2].

No predictor in this additive class has smaller fixed-threshold mean squared
error. This is the classical orthogonal-projection principle, not a new
lower-bound technique. It excludes further gains by improving either
axis-only correction and adding them, but does not exclude nonlinear
combinations of both axes, interactions between their summaries, or general
sumset algorithms. If t is data-dependent, this fixed-threshold optimality
statement cannot be applied without a separate argument.

H_n is not necessarily a CDF: it can fail monotonicity or leave [0,1]. Thus
the uniform error below is a CDF-approximation norm, not literally a
Kolmogorov distance between two probability laws. Integer positional
predictors do not need to be monotone, as the repair lemma shows. Clipping
H_n into [0,1] can only improve its pointwise error, but does not establish
monotonicity. No monotonicity assumption is used below.

## 2. Exact uniform-input constants

Suppose P=Q=Uniform[0,1]. Put U(z)=min(1,max(0,z)). The population convolution
is F(t)=t^2/2 for 0<=t<=1 and 1-(2-t)^2/2 for 1<=t<=2, extended by 0 and 1.

For 0<=t<=2 let u=min(t,2-t). Integration gives

    A=B=u^3/3-u^4/4,
    C=u^2/2-2u^3/3+u^4/4.

Both vanish outside [0,2]. At t=1 in particular,

    Var(F_n(1))              = (2n+1)/(12n^2),
    E[(F_n(1)-H_n(1))^2]     = 1/(12n^2).

Multiplying by n^4 gives the rank-count mean squared errors. Their RMS sizes
are n*sqrt(2n+1)/sqrt(12) and n/sqrt(12), respectively: an exact MSE improvement
factor 2n+1. These formulas are for the fixed threshold 1, not an individual
randomly chosen sum and not the maximum over thresholds.

The ordinary CLT for the two sample means, with the residual's L2 bound,
also gives sqrt(n)(F_n(1)-1/2) -> Normal(0,1/6). Thus the n^(-1/2) fluctuation
of the uncorrected population predictor is real, not just slack in a bound.

## 3. Uniform expected error without a logarithm

For arbitrary P,Q as above, define Z=sup_t |F_n(t)-H_n(t)|. We prove

    E[Z] <= 176/n,                                      (1)
    ||Z||_p <= 90p/n  for even integers p>=2.            (2)

Constants are deliberately coarse; the content is the uniform 1/n rate.
No bounded density, continuity, bounded support, or moment assumptions are
needed. For unequal sample sizes m,n, replace n by sqrt(mn).

### Double symmetrization

With h_t(x,y)=1{x+y<=t}, the residual is
(P_n-P)(Q_n-Q)h_t. Symmetrize first over X, then over Y, using independent
Rademacher signs epsilon_i and eta_j. Jensen's inequality with ghost samples
and the triangle inequality give, for every p>=1,

    ||Z||_p <= (4/n^2) (E[(sup_t |sum_ij epsilon_i eta_j h_t(X_i,Y_j)|)^p])^(1/p). (3)

The right-hand side is 4/n^2 times the Lp norm of the randomized supremum.
For p=1 this is the usual expected-supremum symmetrization. Conditioning
on one sample and its signs before the second symmetrization is valid
because the other sample remains independent.

### A finite bilinear-sign moment bound

For any real matrix A and even p>=2,

    ||epsilon^T A eta||_p <= p ||A||_F.                 (4)

To see this without invoking a general chaos theorem, expanding an even
moment of a Rademacher sum gives

    ||sum_i c_i epsilon_i||_p <= sqrt(p) (sum_i c_i^2)^(1/2).

Indeed only even powers survive, their coefficients are bounded by the
Gaussian pairings, and (p-1)!! <= p^(p/2). Apply this inequality conditionally
on eta, then the triangle inequality in L_(p/2) for the sum of row squares,
then the same inequality to each row's eta sum. This proves (4).

### Dyadic prefixes

Condition on the realized X,Y. Order the N=n^2 index pairs by their sums,
breaking ties arbitrarily, and append zeros to length M, the next power of
two >=N. Every threshold selects a prefix of this ordering; including extra
prefixes that split ties can only increase the bound. This sorting is an
analysis device, **not preprocessing performed by the predictor**.

Every proper prefix decomposes into at most one dyadic interval of each
level k>=1, with interval length M/2^k; the full prefix is covered separately
by the root. At level k there are 2^k intervals. Each interval corresponds
to a 0/1 matrix with squared Frobenius norm at most M/2^k. For q=2(k+1),
(4) and the Lq bound on a maximum imply

    E[max_intervals |sum_interval epsilon_i eta_j|]
        <= (2^k)^(1/q) q sqrt(M/2^k)
        <= 4(k+1)n*2^(-k/2).

The root has L2 norm exactly n (distinct sign products are orthogonal).
Set r=1/sqrt(2). Summing levels and using (3) gives

    E[Z] <= (4/n)[1+4 sum_(k>=1)(k+1)r^k]
          = (4/n)[1+4((1-r)^(-2)-1)] < 176/n.

For an even p>=2, use q=p+2k at level k, and the root bound pn. Minkowski
and the same calculation give

    ||Z||_p <= (4/n)[p + 2p*r/(1-r) + 4r/(1-r)^2] <= 90p/n.

This proves (1)-(2). Markov applied to the pth moment gives

    Pr(Z > 90 e p/n) <= exp(-p).

Choose the smallest even p>=max(2,log(1/delta)). Thus the uniform error is
O((1+log(1/delta))/n) with probability at least 1-delta, with no log n
factor at fixed confidence. For delta=n^(-a), the bound is O(log n/n).
Equivalently, E[sup_t |n^2 F_n(t)-n^2 H_n(t)|] <= 176n.

For uniform inputs this expected maximum rank error is actually Theta(n).
Put W=F_n(1)-H_n(1). The exact variance gives ||W||_2=1/(sqrt(12)n),
while (2) gives ||W||_4<=360/n. Holder interpolation yields

    E|W| >= ||W||_2^3 / ||W||_4^2
           >= 1/(12^(3/2)*360^2*n).

Combine this with (1) and multiply by n^2. The lower constant is very loose;
this argument establishes the scale, not a useful numerical constant.

## 4. A smaller explicit constant for uniform inputs

The previous constants can be large. A separate elementary bound, sometimes
numerically better despite a log n factor, is available for Uniform[0,1]:
with probability at least 1-delta,

    Z <= sqrt(log(4/delta)*log(4(2n^2+1)/delta))/n + 2/n^2.    (5)

**Proof.** Let Delta_X=||F_(P_n)-U||_infinity. DKW-Massart gives
Delta_X<=sqrt(log(4/delta)/(2n)) except with probability delta/2.
Conditional on X, write

    F_n(t)-H_n(t) = (Q_n-Q)g_t,
    g_t(y)=F_(P_n)(t-y)-U(t-y).

The values of g_t lie in [-Delta_X,Delta_X]. Hoeffding's bounded-variable
inequality and a union bound over the 2n^2+1 points k/n^2 in [0,2] therefore
bound the maximum grid error by

    Delta_X*sqrt(2 log(4(2n^2+1)/delta)/n)

with conditional failure probability at most delta/2. H_n is 2-Lipschitz:
where derivatives exist, its two empirical clipped-linear terms each have
derivative in [0,1], and F' lies in [0,1], so H_n' lies in [-1,2]. Between
adjacent grid points, monotonicity of F_n and this Lipschitz bound increase
the error by at most 2/n^2. Outside [0,2] the error is zero. This proves (5).

Unlike applying DKW to all n^2 sums, this proof applies it only to the
independent X observations, and conditions correctly before treating Y.

## 5. Evaluate all uniform-input predictions in quadratic time

For a sorted axis z_1,...,z_n with prefix sums S_k, let

    l(t)=#{z_k<=t-1},    u(t)=#{z_k<=t}.

Then exactly

    sum_k U(t-z_k) = l(t) + (u(t)-l(t))*t - (S_(u(t))-S_(l(t))).

Within a row t=X_i+Y_j is nondecreasing in j. The two indices for each of
the two axes only advance, each at most n times per row. After O(n) prefix
preprocessing, all N predictions n^2 H_n(X_i+Y_j) therefore take O(N)
arithmetic operations and at most 4N pointer advances. Resetting these
pointers between rows is explicitly charged: unlike the failed insertion
algorithm, each pointer traverses an axis of length n, not a growing list
of up to n^2 sums. Sorting unsorted axes costs O(n log n), within the O(N)
budget. No unknown ranks, output sorting, population fitting, or floor
operation is used to generate these real-valued predictions.

## 6. What is and is not improved

| Quantity | Population convolution F | Corrected predictor H_n |
|---|---|---|
| CDF RMS error at t=1, uniform axes | sqrt((2n+1)/(12n^2)) | 1/(sqrt(12)n) |
| Rank-count RMS error there | n sqrt(2n+1)/sqrt(12) | n/sqrt(12) |
| Expected maximum CDF error | O(n^(-1/2)), using marginal DKW | O(1/n) |
| Batch evaluation at all sums, uniform axes | O(n^2) | O(n^2) |
| General worst-case guarantee | none of the random-input rates | none of the random-input rates |

The [repair reduction](sumset-rank-certificates.md) or existing error-sensitive
sorting results still give an O(N log n) upper bound, not O(N), from these
rank-error guarantees. At fixed threshold 1 the residual rank RMS is exactly
n/sqrt(12), so this particular predictor is not uniformly constant-accurate.
The additive-class optimality also makes n^2/12 a lower bound on rank-count
MSE at this threshold for every additive axis predictor. This is not a lower
bound on sorting or on a predictor that uses interactions between the axes.

Computing the residual exactly is computing the missing two-sample
interaction (P_n-P)(Q_n-Q)h_t. The two-sample bilinear decomposition has
no further orthogonal order beyond this term: calling something a
"higher-order correction" does not automatically supply another small
error or a cheap algorithm. A further advance must exploit its structure.

The known-population assumption matters. For the deterministic distinct-sum
family X_i=i/(10n), Y_j=j/(10n^2), the uniform-model predictor has

    F_n(1/2)-H_n(1/2) = 7/40-1/(20n^2).

This is a constant CDF error and Theta(N) rank error, despite a quadratic
evaluation cost. The random-input theorem is not contradicted: this family
is not an iid uniform model. Replacing the known population CDFs by their
full empirical CDFs makes the convolution problem reappear in the evaluation
of H_n, so that substitution does not yield a free distribution-free oracle.

## 7. Evidence and next question

The subsequent [ordered-bucket repair note](sumset-bucket-repair.md) establishes
expected quadratic full sorting for bounded-density random inputs with
unit-cost floor. It bypasses global rank prediction by controlling local
bucket crowding. Thus the projection residual does not obstruct quadratic
sorting in that stronger, distributional model.


`sumset_projection.py --verify` compares the sweep with the direct formula
using Fractions, exhausts small discrete probability spaces to check the
projection variance and orthogonality independently, and checks the exact
uniform constants and the adversarial mismatch. The script's sorting of
Cartesian sums occurs only when measuring prediction errors in diagnostics.

`python3 -m xy.sumset_projection --verify --experiment` regenerates
`xy/results/sumset-projection.json`. The 32-trial seeded diagnostics per size
are not evidence for the proved rates or a performance benchmark. For n=256,
the median maximum error at realized sums fell from about 939 ranks to 143;
the exact constants and uniform proof carry the mathematical claims.

The focused algorithmic question is now: can the degenerate interaction's
rank information be recovered or repaired in O(N) total work, using the
additive structure rather than treating O(n)-wide uncertainty intervals as
independent sorting problems? A useful intermediate target is an explicit
parameterized bound in terms of this interaction, with all prediction and
repair costs charged. Neither such a bound nor a worst-case improvement is
established here.

## Sources and relation to existing work

- [Hoeffding (1948), A Class of Statistics with Asymptotically Normal Distribution](https://doi.org/10.1214/aoms/1177730196): classical U-statistic and projection background. The two-sample formulas used here are derived explicitly above.
- [Arcones and Gine (1993), Limit Theorems for U-Processes](https://doi.org/10.1214/aop/1176989128): existing process theory using randomization, decoupling and Rademacher chaos. The nested-threshold proof here is elementary and does not assert an advance on that theory.
- [Massart (1990), The Tight Constant in the Dvoretzky-Kiefer-Wolfowitz Inequality](https://doi.org/10.1214/aop/1176990746): the marginal empirical-CDF inequality in (5).
- [Hoeffding (1963), Probability Inequalities for Sums of Bounded Random Variables](https://doi.org/10.1080/01621459.1963.10500830): the conditional bounded-variable step in (5).
- [Bai and Coester (2023), Sorting with Predictions](https://proceedings.neurips.cc/paper_files/paper/2023/hash/544696ef4847c903376ed6ec58f3a703-Abstract-Conference.html): existing sorting algorithms with runtime sensitive to positional prediction errors.

The heap-inversion CLT is a different statistic and supplies none of these
sumset CDF bounds. The connection is methodological (projection of dependent
pair statistics), not an implication from one theorem to the other.
