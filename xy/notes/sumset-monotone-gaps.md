# Near-affine sumset sorting with monotone gaps

Status: proved O(n^2 log(W+1)) parametric bound; quadratic when the monotone-gap axis is near-affine (W=O(1)); exact-frontier refinement.

The smooth nonperiodic obstruction to exact progression covers has a different
quadratic algorithm. If one sorted axis has monotone adjacent gaps and stays
within a constant number of progression steps of its endpoint chord, all
Cartesian sums can be sorted in O(n^2) total time. The other axis is arbitrary.
The construction permits the within-level order to change and charges every
repair, then merges the overlapping levels with a bounded heap.

The bounded-inversions repair method is classical: see Kravets and Park,
*Selection and Sorting in Totally Monotone Arrays*, Mathematical Systems
Theory 24 (1991), 201–220, Section 4,
[DOI](https://doi.org/10.1007/BF02090398). Their insertion-sort reuse argument
also covers a bounded number of crossings per pair. Here we apply that method
to moving reference levels of an additive matrix, with row activation and
expiration, and bound the additional work needed to merge the levels globally.

## 1. The bound and its model

Let X and Y each have n entries, with sorted Y satisfying either

    Y_(j+2)-Y_(j+1) >= Y_(j+1)-Y_j  for all j,

or the reverse inequalities. Call these cases convex and concave, respectively.
Repeated values and equal sums are allowed. The output contains every indexed
pair once, ordered by `(X_i+Y_j, i, j)` after sorting the axes.

For nonconstant Y and n>1 define

    d = (Y_(n-1)-Y_0)/(n-1),
    e_j = Y_j-Y_0-j*d,
    E = max_j e_j-min_j e_j,
    W = 1+ceil(E/d).

**Theorem.** The complete output can be computed deterministically in

    O(n^2 log(W+1)) time,

using O(nW) auxiliary storage beyond the output. This includes sorting both
axes, checking the hypothesis, choosing d, discovering reference levels,
repairing their orders, and merging them. Always 1<=W<=n. Constant Y is
handled directly in O(n^2).

The model charges exact real comparisons and arithmetic at unit cost, plus
ordinary bounded-integer indexing. No real-valued floor, random-input law,
bounded numerical range or supplied partition is assumed. Integer quotients
and the ceiling in W are found by bounded binary searches. The executable uses
integers/Fractions to make its checks exact; Python rational bit complexity
is not the unit-cost arithmetic bound asserted here.

## 2. Charged reference-level discovery

Sort X and Y in O(n log(n+1)), and compute the profile above in O(n).
For monotone gaps, the chord errors all have one sign and have magnitude at
most (n-1)d, so E/d<=n-1. Search integers 0,...,n-1 for ceil(E/d).

Split X whenever a consecutive gap is at least n*d. Such clusters have
separated sum ranges: Y's actual span is (n-1)d, so every sum from the later
cluster exceeds every sum from the earlier cluster by at least d. This is
valid for arbitrary E, not only when E<d.

In a cluster of size s with first entry o, compute integers q_i satisfying

    q_i*d <= X_i-o < (q_i+1)*d.

The cluster span is less than (s-1)n*d; consequently binary search on
0<=q_i<s*n suffices, at O(log(sn+1)) cost per row. The q_i are nondecreasing.
Write r_i=X_i-o-q_i*d, so 0<=r_i<d; the algorithm need not store r_i.

Row i contributes to reference levels

    ell=q_i,...,q_i+n-1,

with column j=ell-q_i. Scan levels 0,...,q_last+n-1. There are at most sn
levels in this cluster, hence at most n^2 overall. Each output entry appears
in exactly one level. Empty levels do not invalidate this scan bound.

## 3. Reusing order costs only O(n^2)

Keep the row identities from the preceding level in its sorted order.
Filter out expired rows and append the newly active rows, in index order.
Generate their actual decorated sums and insertion-sort this sequence.
Save the resulting row order for the next level.

For two rows i and k that survive a transition, suppose q_i<=q_k. Their
numeric difference in level ell is

    D(ell)=X_i-X_k+Y_(ell-q_i)-Y_(ell-q_k).

If g_j=Y_(j+1)-Y_j, then

    D(ell+1)-D(ell)=g_(ell-q_i)-g_(ell-q_k).

This is nonnegative in the convex case and nonpositive in the concave case.
Each pair is simultaneously active on one interval, so its relative order
changes at most once during subsequent levels. Index tie-breaking is fixed
for distinct rows and preserves this single-crossing property, including
zero plateaus. If q_i=q_k the numeric difference is constant.

There can additionally be one inversion for a pair when its second member
first joins the active list. Insertion sort performs one shift per inversion
of its input sequence. Therefore the total shifts in a cluster are at most

    2*binom(s,2)=s(s-1).

Summed over clusters, this is at most n(n-1). The total number of entries
in all levels is n^2. Filtering, generating entries, saving row orders and
insertion-sort comparisons therefore take O(n^2) total work. Expired rows
are removed at most once, so filtering also adds at most n final visits.

This is the bounded-inversions argument of Kravets–Park applied to a partially
defined level-by-row array. Merely sorting the levels would not finish the
problem: consecutive levels can overlap in value.

## 4. A heap of at most W overlapping levels

Put C=o+Y_0+min_j e_j. Every entry in level ell lies in

    [C+ell*d, C+(ell+1)*d+E).

The upper endpoint is strict because r_i<d. Maintain one heap head for each
nonempty sorted level list. After inserting level ell, repeatedly emit the
smallest available decorated sum while its numeric value is strictly less
than C+(ell+1)d, advancing that list's head after each emission.

Unseen levels have every value at least C+(ell+1)d. Thus each emission is
globally safe. Equality is retained until the relevant future levels are
generated, preserving the specified tie order. After the last level, flush
the heap. Separated clusters may be concatenated in order.

Let t=ceil(E/d). After draining level ell, every level m<=ell-t is exhausted:
its strict upper bound is at most C+(ell+1)d. Thus at most t previous levels
remain, and inserting the next level produces at most t+1=W live lists.
Every entry is pushed and popped once, each in O(log(W+1)) work. Every live
list contains at most n entries, yielding O(nW) auxiliary storage. Together
with Sections 2–3, this proves the theorem.

## 5. The endpoint slope minimizes this overlap parameter

This reference step does not require a search over candidate real slopes.
For any a>0 let E(a) be the oscillation of Y_j-Y_0-j*a. The endpoint slope
d minimizes E(a)/a, and therefore minimizes the resulting ceiling bound W.
This is optimality for this parameter, not for all sumset sorting algorithms.

For convex Y the maximum chord error is at an endpoint. When a<=d,

    E(a)/a = max_j [(Y_(n-1)-Y_j)/a - (n-1-j)],

which is nonincreasing in a. When a>=d,

    E(a)/a = max_j [j-(Y_j-Y_0)/a],

which is nondecreasing in a. Here sortedness ensures the differences in
numerators are nonnegative. Both formulas agree at d.

For concave Y the minimum error is at an endpoint. The two formulas are

    a<=d: E(a)/a = max_j [(Y_j-Y_0)/a-j],
    a>=d: E(a)/a = max_j [(n-1-j)-(Y_(n-1)-Y_j)/a].

They have the same decreasing/increasing behavior, proving the claim.

## 6. A nonperiodic quadratic family now sorts in quadratic time

Take any X and

    Y_j=j +/- epsilon*j^2/n^2,  0<epsilon<1/2,  n>=3.

Y is strictly increasing with monotone gaps. Its endpoint slope and errors are

    d=1 +/- epsilon*(n-1)/n^2,
    e_j= +/- epsilon*j*(j-(n-1))/n^2.

Thus 0<E<=epsilon/4<d, so W=2 and the complete sorting cost is O(n^2).
No constraint on X's gaps or span is needed.

The [exact-cover obstruction](sumset-progression-stability.md) proves that
the plus family has no three-term arithmetic subsequence: every exact
progression cover needs ceil(n/2) pieces. The same argument works with the
minus sign. Consequently a small exact cover is not necessary for quadratic
sorting. This construction resolves that obstruction's sorting instance,
without invalidating the obstruction to exact covers.

For contrast, Y_j=j^2 has d=n-1 and

    E=floor((n-1)^2/4),

so W=Theta(n). This proof then gives O(n^2 log n), not quadratic time.
A separate classical [lattice implementation](../sumset_lattice.py) sorts this
integer family with arbitrary X in O(n^2); its docstring gives the complete
polynomial-span certificate and cost proof. It uses stable counting passes
on precomputed bounded integer digits and assumes no real-valued floor.
The alternating perturbation with cubic pair reversals has nonmonotone gaps
and is outside this theorem; it remains quadratic by the two-piece method.

## 7. Verification and what remains

Run `python3 -m xy.sumset_monotone_gaps` to reproduce
`xy/results/sumset-monotone-gaps.json`. Verification includes:

- 11,461 exact full-output comparisons with an independent Cartesian sort,
  including ties, flat gaps, negative coordinates and separated X clusters.
- 3,145 independent replays counting inversions of successive active orders,
  checking the recorded insertion shifts rather than just the final output.
- 590 endpoint-slope comparisons against alternative positive slopes.
- 76 larger rational-input checks of the two smooth nonperiodic families.
- 13 rejections of nonmonotone-gap inputs; the restricted routine reports
  a failed hypothesis rather than silently applying its time bound.

All accepted cases also check output count, scanned levels, total shifts and
the live-heap bound. At n=128 the dense-X smooth convex diagnostic emits
16,384 entries using 8,001 insertion shifts and a peak of two live levels.
Its 45,329 charged value comparisons include axis sorting, profile validation,
quotient searches, repair, heap comparisons and emission boundaries. These
are operation counts, not a wall-time or bit-complexity benchmark. The broad
convex diagnostic reaches 33 live levels, and a flat-prefix/last-jump case
reaches 127, exercising the overlap bound far beyond the quadratic subclass.

The specific progress is a fully charged additive-level construction and
overlap bound, with a nonperiodic quadratic-time corollary. The reusable
insertion-sort principle itself is established prior art. A bounded search
for convex-axis, progression and perturbed X+Y sorting did not identify an
exact matching theorem; that does not establish priority. Kravets–Park's
Section 5 distinguishes row sorting from globally sorting a totally monotone
array. Its lower bound for the latter does not transfer to this additive
subclass, whose entries have additional constraints.

## 8. An exact future minimum without an oracle

Return to the monotone-gap construction with q_i and reference level ell.
After generating a level, each previously activated nonexpired row i has
generated columns 0,...,j, where j=ell-q_i. Its smallest unseen decorated
entry is

    (X_i+Y_(j+1), i, j+1)               if j+1<n.

Among rows not yet activated, only the next row in sorted-X order need be
examined: its (X_i+Y_0,i,0) is their smallest entry. Take the minimum of these
candidates, denoted F_ell. If there is no candidate, all entries have been
generated and the heap can be flushed.

The active rows are already scanned to generate the level. Testing their
next entries adds at most n^2-n sum evaluations in total; testing the next
unactivated row adds at most one evaluation per scanned level, hence at most
n^2 more. Finding each minimum during that scan has the same O(n^2) total
cost. No sorted-output information is used.

Emit all generated heap entries whose decorated key is less than F_ell.
Every unseen entry is at least F_ell, so these emissions are safe, even with
equal numeric sums. This is the strongest safe boundary based solely on the
exact next unseen entry. It does not compute the remaining output order.

Let omega be the peak number of live level lists under this rule. Because
the actual future minimum is at least the old uniform lower bound, the new
rule retains a subset of the old rule's entries after every level. Thus
omega<=W, and the fully charged time is

    O(n^2 log(omega+1)),

with O(n*omega) auxiliary space. This input-sensitive improvement is optional:
`xy.sumset_monotone_gaps.run(x,y,exact_frontier=True)`. The original default
and its saved results remain unchanged. Additional arithmetic and comparisons
can outweigh the heap savings on some instances; the refinement is not a
claim of uniformly fewer operations.

## 9. Literature boundary

[Kravets–Park (1991)](https://doi.org/10.1007/BF02090398), Sections 4–5,
distinguish reusing row orders from globally sorting a totally monotone
array. Their general-array sorting lower bound does not apply to the much
more restricted additive subclass. Conversely, the fact that the original
X+Y matrix satisfies the Monge identity with equality cannot by itself supply
an improvement: that identity holds for every arbitrary X and Y.

[Chan (SODA 2021)](https://doi.org/10.1137/1.9781611976465.88) gives expected
O(n+K) time for reporting K smallest entries of an n-by-n Monge matrix in
arbitrary order. This is useful selection machinery, but setting K=n^2
does not sort the output. Repeated selection would require a separate charge
for every stage and for retaining the structure after exclusions. Neither
this paper nor the row-sorting theorem licenses a free global merge.

## 10. Reproduction and limits

```sh
python3 -m xy.sumset_monotone_gaps --verify
python3 -m xy.sumset_merge_frontier --verify
```

The exact-frontier suite runs 11,461 full-sort cases, including ties and
3,145 independent repair-count replays. At n=128 it reduces peak live lists
from 32 to 1 on a column-separated case, but leaves 32 on the dense convex
obstruction and 127 on a flat-prefix/jump case. Its extra comparisons can
increase the total count. The results are exact rational operation data,
not wall-time or bit-complexity benchmarks.

A [separate obstruction note](sumset-level-obstructions.md) proves quartic
inversions in concatenated levels and Theta(n) overlap even with the exact
frontier. The [lattice-with-drift theorem](sumset-lattice-drift.md) proves a
different quadratic algorithm for bounded integer coordinates plus alpha*j,
including j^2+sqrt(2)*j, and discovers its representation from Y in the given
order, with unknown translation and positive scale. Neither statement changes
the limitation of this theorem: the quadratic corollary needs W=O(1), hence a
near-affine axis.
Monotone gaps alone do not remove the logarithm when W=Theta(n).
