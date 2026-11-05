# Stability of shared order: a margin and two obstructions

Status: Restricted margin certificate and proved repair/exact-cover obstructions.

Write a sorted axis as Y_j=y_0+j*d+epsilon_j, with d>0, and define

    E=max_j epsilon_j-min_j epsilon_j.

Only the oscillation E matters to comparisons; a common shift has no effect.
This note gives a sufficient certificate for retaining the exact-progression
order, then shows why small perturbation amplitude alone controls neither
pairwise repairs nor the size of an exact arithmetic cover.

## 1. A sufficient margin certificate

Use the [one-progression construction](sumset-one-progression.md) on X with the
reference step d and length n. Split X at consecutive gaps at least n*d.
In each cluster, compute the bounded quotients and sorted remainders

    0<=r_(1)<=...<=r_(s)<d.

Define that cluster's circular spacing by

    delta = min({r_(t+1)-r_(t): 1<=t<s} union {d+r_(1)-r_(s)}).

For a singleton, delta=d. Let Delta be the minimum over clusters.
If E<Delta, the full ordering for the reference progression remains valid
for the perturbed Y.

Proof: within a level, consecutive active remainders are separated by at
least delta. Across different levels in the same cluster, the minimum
possible separation is at least d+r_(1)-r_(s)>=delta. Across clusters it is
at least d>=Delta. Hence every consecutive reference sum differs numerically
by at least Delta. Perturbing their column values changes this difference
by at most E, leaving it strictly positive. This proves the claim and fixes
all decorated ties automatically on accepted instances. Repeated remainders
make Delta=0 and this sufficient certificate rejects; rejection is inconclusive.

Discovering Delta uses bounded integer searches and remainder sorting in
O(n log(n+1)) work. Compute the n errors and E in O(n). If accepted, consume
the reference progression stream and substitute each actual Y value at
emission, for O(n^2) total time. `certified_sort` in
`sumset_progression_stability.py` implements this certificate for a **supplied**
reference step. It returns `None` if the certificate fails; it does not infer
that no other step or method can succeed.

This bound is deliberately sufficient: it uses all cluster remainders, even
if some pairs never occur in the same active level. No sharpness claim is made.

## 2. Arbitrarily small alternating errors cause cubic pair reversals

Fix 0<epsilon<1/4 and n>=3. Let

    X_i=i+r_i,    r_i=epsilon*i^2/(4n^2),
    Y_j=j+epsilon*(-1)^j,                 0<=i,j<n.

Both axes are strictly increasing and non-arithmetic. All n^2 sums are
distinct. In reference level k=i+j, their values are

    k+r_i+epsilon*(-1)^(k-i).

Within either row parity, the order is the increasing r_i order. Every
opposite-parity pair reverses when k changes by one, provided both rows
survive into the next level: their perturbation difference changes from
2*epsilon to -2*epsilon, while |r_i-r_l|<epsilon/4.

Rows i and i+a are simultaneously active for n-a levels. They therefore
survive together across n-a-1 transitions. Their parities differ exactly
when a is odd. The total number of pair-order reversals is exactly

    T_n = sum_(1<=a<n, a odd) (n-a)(n-a-1)
        = (2n^3-3n^2-2n+3*(n mod 2))/12
        = n^3/6+O(n^2).

Distinctness follows because within a parity the r_i are distinct, opposite
parities differ by more than their remainder spread, and different reference
levels are separated by at least 1-2*epsilon-epsilon/4>0.

The count is independent of epsilon's magnitude. It still holds for
epsilon=10^(-12), or for an arbitrarily smaller positive value.

Thus a method that processes every pair reversal, or repairs each survivor
permutation using adjacent swaps, can require Theta(n^3) work despite tiny
perturbations. This is **not** a lower bound for general repair, block moves
or full sorting. Entire parity groups can change order together, and the
Y axis is the union of two arithmetic subsequences (even and odd j), both
with step 2. The [progression-cover algorithm](sumset-progression-cover.md)
finds that structure and sorts the same family in O(n^2).

This is the relevant distinction: pairwise disagreement can be cubic while
a compact description of how to reorder the groups remains cheap.

## 3. Tiny smooth errors can destroy every long exact progression

For any 0<epsilon<1/2, instead take

    Y_j=j+epsilon*j^2/n^2,    0<=j<n.

Its distance from the reference progression is less than epsilon; its second
differences are the constant 2*epsilon/n^2. Nevertheless there is no three-term
arithmetic subsequence.

Indeed, for i<j<k, the equation 2Y_j=Y_i+Y_k would require

    2j-i-k + epsilon*(2j^2-i^2-k^2)/n^2 = 0.

The second term has absolute value less than 2*epsilon<1. The integer term
must therefore be zero. Then i+k=2j, and the second term equals

    -2*epsilon*(j-i)^2/n^2 < 0,

a contradiction. Every exact arithmetic piece has at most two entries,
so any disjoint progression cover has at least ceil(n/2) pieces. Adjacent
pairs achieve this bound. The adjacent-gap sequence is strictly increasing,
so its shortest finite-word period is n-1.

This closes small amplitude or smoothness alone as a route to constant-size
**exact** covers, including covers found by a more sophisticated oracle. It
does not rule out approximate covers, margin certificates, richer shared
order, or a faster way to combine many pieces.

The subsequent [monotone-gap construction](sumset-monotone-gaps.md) now sorts
this entire smooth family with arbitrary X in O(n^2), by allowing the shared
order to change and merging at most two live reference levels. Thus the
linear exact-cover lower bound remains valid, but it is not an unresolved
sorting obstruction for this particular family.

## 4. Verification and implications

Run `python3 -m xy.sumset_progression_stability` to regenerate
`xy/results/sumset-progression-stability.json`.

The script tests 3,477 exact margin candidates, including 120 accepted outputs
checked by independent full sorting, plus 39 larger nonuniform positive-margin
cases. Sixty alternating-error cases check T_n by independently sorting each
level and counting inversions between surviving row orders, then confirm
two-piece sorting gives the complete answer. Sixty smooth-perturbation cases
check every triple directly and verify the optimal ceil(n/2) cover count.

At n=128 the alternating family has 345,408 pair reversals and 16,384 output
entries, for both epsilon=1/8 and epsilon=10^(-12). The automatic two-piece
sort makes 22,582 charged value comparisons on either case, plus separately
recorded heap and active-list work. Pair reversals and value comparisons are
different units; the comparison illustrates why processing each reversal
is unnecessary, not a timing benchmark.

The resulting research boundaries are concrete: a certified margin is enough
for zero repair; periodic perturbations admit a constant-piece method even
when pairwise repair is cubic; and smooth tiny perturbations can force a
linear number of exact pieces. The monotone-gap continuation supplies the
richer shared-order bound for convex and concave perturbations with bounded
normalized chord error. Extending to large overlap or general nonmonotone
perturbations still needs additional structure.
