# Sumset rank prediction: sufficient guarantees and a restricted obstruction

Status: Restricted rank-repair bounds and counterexamples; general quadratic sorting unestablished.

This note concerns **full sorting**, retaining all n^2 sums. It does not change
the optimal unordered-selection results in [the X+Y note](xy-investigation.md).
The inputs are sorted length-n real arrays; arithmetic and comparisons have
unit cost. Let N=n^2 and R(t)=#{(i,j):x_i+y_j<=t}. The empirical CDF is R/N.

## 1. Rank prediction can reduce sorting to local repair

For distinct keys s, let r(s) be its zero-based rank. Suppose a procedure
produces integer predictions p(s), with |p(s)-r(s)|<=D for every key, in
total time A. Clip predictions to [0,N-1]. Counting-scatter the keys by p
using N buckets. This costs O(N) and produces an array in which every key
is displaced by at most 2D from its true position.

**Proof.** If r(b)>r(a)+2D, then p(b)>p(a), so b cannot precede a in the
scattered array. Similarly, r(b)<r(a)-2D forces b to precede a. These two
facts bound a's resulting position between r(a)-2D and r(a)+2D, even if
predictions tie. A heap of the next 2D+1 keys then outputs the smallest
remaining key at each step. Hence the total time is

    O(A + N log(D+2)), with O(N) storage.

If a real-valued function H satisfies sup_t |H(t)-R(t)/N|<=epsilon,
then floor(N H(s))-1 gives D<=ceil(N epsilon)+1. Converting real numbers
to bucket indices must be charged: this reduction assumes supplied integer
predictions, or a model where the needed floor operation is available in
constant time. It is not a justification for silently adding floor to a
comparison/real-RAM model. At ties, R(s)-1 is the last equal-key rank rather
than each item's rank; the distinct-key theorem cannot be applied unchanged.

This is a simple sufficient reduction, not a new sorting theorem.
[Bai and Coester, Sorting with Predictions, NeurIPS 2023](https://proceedings.neurips.cc/paper_files/paper/2023/hash/544696ef4847c903376ed6ec58f3a703-Abstract-Conference.html)
give stronger error-sensitive algorithms. In particular, a constant maximum
error is sufficient, not necessary: their guarantees use aggregate logarithms
of individual errors. Their general-input lower bounds are not lower bounds
for the more restricted X+Y problem.

**Missing ingredient.** Constant-error predictions for all sums in O(N)
total time would suffice. A cheap approximate CDF with polynomial rank error
does not remove the logarithm through the above reduction. Conversely, full
sorting itself supplies exact ranks for the N realized keys, so demanding
these predictions is already close to demanding the desired output.

## 2. Deterministic convolution certificates

For probability measures P,Q and approximations P',Q',

    d_K(P*Q, P'*Q') <= d_K(P,P') + d_K(Q,Q').

**Proof.** For the first difference integrate F_P(t-y)-F_P'(t-y) against Q.
For the second, commute convolution and integrate F_Q(t-x)-F_Q'(t-x)
against P'. Each integral is bounded by the corresponding uniform CDF error.
Independence here means choosing independent uniform indices from the two
fixed input arrays; it does not require random inputs or independent n^2 sums.

Divide each sorted axis into consecutive blocks of at most b entries. Retain
each block's endpoints and weight. Rounding each entry upward to its block
maximum changes its marginal CDF by at most (b-1)/n. Rounding downward to
its minimum has the same bound. Consequently the upper-endpoint sum count
L(t) and lower-endpoint sum count U(t) satisfy, for every real t,

    L(t) <= R(t) <= U(t),
    R(t)-L(t) <= 2n(b-1),  U(t)-R(t) <= 2n(b-1).

These are weighted convolution counts, retaining multiplicity. The bounds
hold with repeated input values and for incomplete last blocks. For m blocks
of equal size b=n/m the guaranteed rank error is O(n^2/m).

**Costs.** One weighted rank query on the two m-element endpoint arrays can
be answered by a weighted staircase in O(m) time. Alternatively materialize
and comparison-sort m^2 weighted endpoint sums in O(m^2 log(m+1)) time,
then use prefix weights and O(log(m+1))-time binary searches. Our reference
checker directly evaluates all m^2 pairs; it is deliberately not the faster
staircase implementation. None of these costs can be treated as free.

## 3. Maxima-only summaries cannot uniformly beat that scale

Restrict the algorithm to the block maxima, block sizes, and the other axis,
without access to the omitted interior entries. If n=mb, there are two
instances with identical summaries but rank counts at one threshold differing
by n(b-1). Any predictor using only that summary therefore has worst-case
absolute rank error at least n(b-1)/2.

**Construction.** Let Y_j=j/(10n). In X's first block, keep its maximum 2,
and let its other b-1 entries be i/(10bn), 0<=i<b-1. In the second instance
add 1 to precisely these b-1 entries. Put all remaining X entries at distinct
integers >=3. Every retained maximum is unchanged. At t=1/2 the first
instance contributes exactly n(b-1) sums and the second contributes none.
All pair sums are distinct in both instances.

This matches the certificate's scale up to constants, but is a lower bound
only for **maxima-only summaries**. It says nothing against richer summaries,
access to the original arrays, adaptive algorithms, or endpoint summaries
that also retain minima. It does not imply a lower bound for X+Y sorting.

## 4. The 2025 insertion claim has a cubic counterexample

[Mundhra, arXiv:2504.16393v1](https://arxiv.org/html/2504.16393v1),
Algorithm 1, takes (n^3+n)/2-1 forward scanning steps on

    X_i=i, Y_j=nj, 0<=i,j<n.

For row 0 there are n-1 advances. For row i>=1, ip starts at i-1,
and cp ends at (i+1)n-1, giving (i+1)n-i advances. Summing proves the
formula. These are successful key comparisons alone, ignoring insertion
and failed-comparison costs. The output is correct and all sums distinct.
Theorem 15 drops nonnegative reset terms from an equality and claims an
upper bound; dropping them gives a lower bound instead. This refutes the
published algorithm's quadratic bound, not the possibility of another
quadratic sumset algorithm. No statement about the author's intent follows.

## Verification

`python3 -m xy.sumset_ranks --verify` checks exact ranks and brackets against
explicit Cartesian sorting, including repeated and negative inputs; checks
prediction repair exhaustively through four keys; verifies the restricted
indistinguishability construction; and counts scans in the published
pseudocode. `xy/results/sumset-rank-checks.json` is regenerated by redirecting
that command's output. Proofs above, rather than these finite checks,
establish the general bounds.
