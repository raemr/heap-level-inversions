# Sorting near an arithmetic progression with monotone gaps

Status: restricted O(n^2 log(W+1)) algorithm; exact-frontier refinement; proved quartic concatenation disorder and linear genuine overlap; the irrational quadratic test family now has a separate O(n^2) construction.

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

## 9. Quartic disorder and linear genuine overlap

For n>=2 set

    X_i=(n-1)i+i^2/(8n^2),    Y_j=j^2,    0<=i,j<n.

Both axes are strictly convex and increasing. All sums are distinct: their
integer parts are (n-1)i+j^2, while row remainders i^2/(8n^2) are distinct
and lie in [0,1/8). Within a row, the square columns are distinct.

Y's endpoint slope is d=n-1, and X has q_i=i. Its reference level is
therefore ell=i+j. Sort each level internally, then concatenate levels in
increasing ell. Consider n=32m and the two rectangles of indexed entries

    B:  0<=i<m,       29m<=j<30m,
    A: 16m<=i<17m,    16m<=j<17m.

Every B entry is generated earlier: its level is at most 31m-2, whereas
every A level is at least 32m. Yet every B value exceeds every A value:

    min B >= 841m^2,
    max A < (32m-1)*17m + (17m)^2 + 1/8
          = 833m^2-17m+1/8 < 841m^2.

Each rectangle contains m^2 entries. Hence the concatenation has at least
m^4=n^4/32^4 inversions. Its trivial upper bound is O(n^4), proving quartic
worst-case growth along this family. Any repair that resolves inversions
one adjacent transposition at a time consequently requires Omega(n^4)
steps. This says nothing against block moves, radix sorting or other global
methods.

The same rectangles prove a genuine live-list obstruction. Immediately after
level 31m-2 has been generated, all B entries have appeared but all A entries
are still unseen. No B entry can yet be emitted, since some future A entry
is smaller. B occupies every level from 29m through 31m-2, totaling 2m-1
distinct level lists. Thus even the exact frontier has

    omega >= 2m-1 = n/16-1 = Omega(n).

Since W=O(n), this family has omega=Theta(n). The logarithm is therefore
not removable from the *bound* merely by sharpening the emission frontier.
It is still not a sorting lower bound: the lattice method sorts the same input in
O(n^2) by exploiting a different representation.

## 10. Literature boundary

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

## 11. Reproducible evidence

Run the following from the repository root:

```sh
python3 -m xy.sumset_lattice --verify
python3 -m xy.sumset_merge_obstructions --verify
python3 -m xy.sumset_merge_frontier --verify
```

They generate the corresponding JSON files in `xy/results/` when their stdout
is redirected there. The checks include:

- 6,640 exact lattice-output comparisons with direct Cartesian sorting;
  880 independently checked digit additions; 11 stability checks; 64 very
  small/large-scale tests; and 35 rejected candidate certificates.
- Independent quadratic inversion counting through n=12, rectangle witnesses,
  and exact global inversion counts through n=256. The same outputs are also
  checked against the lattice sorter.
- The full 11,461-case monotone-gap output suite with the exact frontier,
  including ties and 3,145 independent repair-count replays. The original
  monotone-gap results also regenerate byte-for-byte unchanged.

At n=128, the obstruction family has 16,384 outputs but 6,413,500 inversions
in its sorted-level concatenation. At n=256 those counts are 65,536 and
105,013,550. The rectangle lower bound is deliberately conservative; these
exact counts are diagnostics, not the proof of its exponent.

For the n=128 broad-convex lattice diagnostic, 6,891 real-key comparisons
are accompanied by 65,536 digit additions, 65,536 scatter writes and the
separately recorded digit-search/counting work. These counters must not be
reported as though the key comparisons were the whole runtime.

The frontier diagnostic reduces peak lists from 32 to 1 on a column-separated
case at n=128; it leaves 32 live lists on the quartic family and 127 on the
flat-prefix/jump case. Its extra comparisons can increase the total count.
All results use exact rational arithmetic; timings are not recorded, and
rational bit complexity is separate from the unit-cost theorem.

## 12. The irrational quadratic target is resolved

The lattice result makes integer squares a poor stand-in for the remaining
arbitrary-real difficulty. A more discriminating family is arbitrary X with

    Y_j=j^2+sqrt(2)*j.

Its gaps are strictly increasing. Its endpoint slope is n-1+sqrt(2), while
its chord error is exactly j^2-(n-1)j. Hence E=floor((n-1)^2/4) and W=Theta(n).

It is not contained in any one-dimensional affine integer lattice: since
Y_0=0, such a lattice would make Y_2/Y_1 rational. But
(4+2*sqrt(2))/(1+sqrt(2)) is irrational, as is seen by equating rational and
sqrt(2) coefficients.

Nor does it contain a three-term arithmetic subsequence. For i<j<k,
2Y_j=Y_i+Y_k would force both 2j=i+k and 2j^2=i^2+k^2, whose combination gives
2(j-i)^2=0, a contradiction. Every exact progression cover therefore needs
ceil(n/2) pieces.

These facts exclude a constant W, a single integer lattice, and a constant
exact progression cover on this Y axis. They do not constitute a complexity
lower bound. In fact the full family, with arbitrary real X, admits a
different O(n^2) algorithm in the exact-real-arithmetic/bounded-integer-index
model used above. Its proof and exact implementation are in
[sumset_quadratic_axis.py](../sumset_quadratic_axis.py).

The reduction also covers supplied integer offsets 0<=A_j<=n^p, for any
fixed p>=1, and any real alpha in [0,2], with Y_j=A_j+alpha*j. It does not
assume monotone gaps in this more general case. The coordinates are supplied;
discovering such a representation for an arbitrary Y is not free.

The key steps are:

1. Sort the fractional parts of 0,alpha,...,n*alpha, computing each with a
   bounded binary search. An adjacent pair gives a/q with q<=n and
   |alpha-a/q|<=1/(qn). This is an elementary pigeonhole argument costing
   O(n log n), not an assumed approximation oracle.
2. With d=1/q and delta=alpha-a/q, write Y as an integer multiple of d
   plus delta*j. After a common shift, the error progression lies in [0,d).
3. Cluster X across gaps larger than span(Y), then find each row's integer
   coordinate and remainder in [0,d) using bounded searches. The existing
   progression sorter orders all row remainders plus delta*j in O(n^2).
4. Those sums lie in [0,2d). Split at d and merge the two normalized lists.
   Give each distinct remainder its exact rank. Stable radix sorting by
   bounded integer coordinate, remainder rank, row and column finishes
   the exact decorated order, including carries and ties, in O(n^2).

This explains why the earlier obstruction tests did not settle this family:
the useful progression appears in the **approximation errors**, even though
the original Y has no three-term arithmetic subsequence. No error is dropped
and no minimum gap between output sums is assumed. Sorting near-ties by
floating-point approximations would not establish the theorem.

The executable uses exact Q(sqrt(2)) arithmetic. An independent ordering
oracle encloses sqrt(2) between rationals computed with integer square root;
it does not reuse the production comparison's sign-and-squaring argument.
Tests cover positive, negative and zero approximation errors, rational and
irrational slopes, arbitrary nonmonotone offsets, exact ties, tiny gaps,
large separated X, and Pell near-cancellations beyond floating precision.
Operation data are in
[sumset-quadratic-axis.json](../results/sumset-quadratic-axis.json).

**Assessment.** This resolves the chosen restricted test, not unrestricted
X+Y sorting. Pigeonhole approximation and stable radix sorting are classical;
the combination here is elementary and its priority is unestablished. The
targeted literature search found no primary source establishing or excluding
this precise restricted reduction; that absence is not evidence of novelty.
The arithmetic and integer-index model, supplied coordinates, and fixed p
are essential to the stated bound. Python's exact-number bit costs and the
radix bookkeeping must not be hidden behind a count of real comparisons.

A useful next extension is to replace j by supplied polynomially bounded
integer coordinates B_j. The residual axis would then be a small scaled
integer lattice rather than a progression. The existing lattice theorem
suggests a route, but generating a sufficiently accurate approximation by
enumerating all B possible multiples can exceed quadratic time. An efficient,
charged approximation routine and its integration remain to be written;
this file does not claim that extension as implemented or verified.
