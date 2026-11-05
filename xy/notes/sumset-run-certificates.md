# Whole-run certificates for full Cartesian-sum sorting

Status: Restricted certified quadratic classes and a fixed-palette obstruction.

This continues [structured repair](sumset-structured-repair.md). The objective
is to remove decisions and queue updates for whole stretches of output,
while charging the discovery of each stretch and every output write.

The results here are an implemented, run-sensitive merge bound; a cheap
certificate giving quadratic full sorting on a restricted deterministic
class; and an obstruction to **any fixed finite palette of straight-line
batch directions**, even when directions can change between batches.
These are elementary consequences of standard merging and additive order.
No improved arbitrary-input X+Y bound or novelty claim follows.

## Model and implementation

Let both input axes have length n and let N=n^2. Sort the axes first and
write K(i,j)=(X_i+Y_j,i,j) in lexicographic order. All N entries are retained,
including repeated numerical sums. Indices refer to the sorted axes. Arithmetic
and comparisons on exact values, and operations on bounded array indices,
have unit cost; arbitrary-precision bit costs are not being bounded.

`sumset_runs.py` provides three complete modes:

- `rows`: merge the n sorted rows, galloping through each winning stretch.
- `sampled_rows`: generate n sampled thresholds, staircase-classify row
  segments, and apply the same run merge separately in each bucket.
- `certified`: first test consecutive row and column ranges. If either
  concatenates, emit it. Otherwise test antidiagonal order and separation.
  Concatenate separated antidiagonals, merge ordered but overlapping ones,
  or fall back to row merging when their internal order is uncertified.

The algorithms use no value-floor, known input law, pre-sorted answer or
oracle quantile. Only `sampled_rows` uses randomness, to sample indices.
The answer returned by Python's `sorted` in verification and diagnostics is
never available to the algorithm. Offline run counts are diagnostics only.

## 1. Maximal winning runs can be discovered cheaply

Consider r disjoint increasing sequences, each supporting constant-time
access to an element by position. Maintain a binary heap of their current
heads. Pop the smallest head, from sequence s. The new heap root is the
smallest head of every competing sequence, so all remaining competitor
entries are at least this key. Exponential search followed by binary search
finds the maximal prefix of s strictly below that root. Emit that entire
prefix and reinsert s's new head, if one remains. When no competitor remains,
emit all of s.

This preserves sorted order and emits precisely one maximal source-sequence
run per heap pop. The search for a winning length l costs O(1+log(l+1)),
including an unsuccessful probe that terminates the search. It searches from
the current head, not the full remaining sequence. Thus, for M output entries
and R source-sequence runs, the total cost is

    O(M + r + R log(r+1)) = O(M + R log(r+1)),

since sum log(l+1) <= sum l = M and r <= M. The proof includes linear heap
construction, two possible heap operations per run, and all M output writes.
It does not treat a run as a free copy of arbitrarily many entries.

For the global row merge, let rho count maximal constant-row stretches of
the sorted output. Including axis sorting, total work is

    O(N + rho log(n+1)).

For sampled buckets, with R_b row runs and r_b nonempty row segments in
bucket b, the full bound is

    O(N + sum_b R_b log(r_b+1)).

The front end constructs and sorts n thresholds in O(n log(n+1)), visits n
rows for each threshold, and makes at most 2n comparisons per staircase.
It stores only nonempty row-segment descriptors, then merges that bucket;
it does not materialize all sums during classification. The total number of
descriptors is at most N, since each describes a disjoint nonempty set of
entries. Boundaries between n+1 ordered buckets split at most n global row
runs, so sum_b R_b <= rho+n. In particular the full bound is also

    O(N + (rho+n) log(n+1)).

This does not establish that sampled buckets improve this run count. They
may reduce queue sizes, but they also pay classification costs. The data show
cases where global row merging is much cheaper than the sampled variant.

The implementation keeps O(n) auxiliary storage beyond the O(N) returned
output: axes, thresholds, one bucket's descriptors and the queue. All modes
retain the O(N log(n+1)) worst-case upper bound.

## 2. Row and column runs can both be almost singletons

Take n>=2 and

    X_i=(n+1)i,  Y_j=n j,  0<=i,j<n.

Every sum equals n(i+j)+i. These values are distinct, since 0<=i<n. They
sort first by d=i+j, then by i. Within each antidiagonal every successive
entry changes both row and column. At boundaries between antidiagonals,
only the first and last boundary retain their row; every boundary changes
column. Consequently

    rho_rows = N-2,    rho_columns = N.

Choosing the better of rows and columns therefore does not guarantee long
batches. This is a statement about those source labels and batching rules,
not a general sorting lower bound, nor a proof that every heap operation
takes logarithmic time on these inputs.

## 3. An O(n) certificate can order entire antidiagonals

Set a_i=X_(i+1)-X_i and b_j=Y_(j+1)-Y_j. On an antidiagonal i+j=d,

    (X_(i+1)+Y_(j-1)) - (X_i+Y_j) = a_i-b_(j-1).

If min a_i >= max b_j, every antidiagonal is increasing in decorated order
as i increases. Equality is permitted because ties increase i. Alternatively,
if max a_i < min b_j, it is strictly increasing in numerical value as i
decreases. The descending orientation deliberately uses a strict condition;
otherwise numerical ties could violate the chosen index tie order.

Scanning the gaps establishes either sufficient condition in O(n) work.
The first and last valid i on diagonal d are

    max(0,d-n+1),    min(n-1,d).

Once its orientation is certified, these endpoints give its minimum and
maximum decorated keys. Compare the maximum of diagonal d with the minimum
of diagonal d+1. If all 2n-2 comparisons pass, concatenate the diagonals.
This needs O(n) certification work and exactly N output writes. Including
sorting arbitrary axes, the full running time is O(N).

If endpoints overlap but internal order is certified, the same galloping
merge can instead merge the 2n-1 diagonals. With tau maximal constant-diagonal
stretches in the output, its time is O(N+tau log(n+1)). No small-tau guarantee
is asserted. When the gap tests fail, the implementation uses the row bound.

Consecutive row ranges and consecutive column ranges are also tested using
their endpoints in O(n). Their internal order already follows from sorted
axes. These tests avoid committing to diagonals on trivially row-separated
or column-separated instances. The implemented choice uses only these
charged tests; it does not know the eventual run counts.

For arithmetic axes with steps a>=b>0, a sufficient strict numerical
separation condition is

    (n-2)(a-b) < b.

Indeed the gap between one antidiagonal's maximum and the next one's minimum
is b-t(a-b) for some 0<=t<=n-2. The symmetric condition applies for b>a.
The family in Section 2 has a=n+1,b=n and passes. Its N-2 row batches become
2n-1 diagonal batches for n>=3. At n=2 the earlier row-range test already passes.

The certificate does not require arithmetic progressions. Exact rational
tests perturb those axes by i mod 2 divided by 10n and j mod 3 divided by
20n, respectively, and verify both orientations. These perturbations keep
the gap and endpoint inequalities valid while removing exact progression
structure in larger instances. They illustrate a sufficient class, not a
characterization of all efficiently sortable inputs.

## 4. No fixed finite palette of straight-line batches suffices

Specify any finite palette of nonzero linear labels

    L_t(i,j)=a_t i+b_t j.

A straight-line batch of type t must have a constant value of L_t. Rows,
columns and antidiagonals correspond to (a_t,b_t)=(1,0),(0,1),(1,1).
Choose a fixed positive integer q with b_t-a_t q != 0 for every t; this is
possible because the palette excludes only finitely many q. Use

    X_i=n i,    Y_j=(q n+1)j.

The sum is n k+j, where k=i+qj. Since 0<=j<n, all values are distinct and
sort by k, then by j. Within a fixed k, consecutive feasible j differ by 1
and i decreases by q. Hence every label changes by b_t-a_t q != 0.

There are at most (q+1)(n-1)+1 nonempty k groups. Every adjacent pair within
one group must be separated by a batch boundary, regardless of which palette
direction is chosen for that batch. Only the at most (q+1)(n-1) boundaries
between groups could avoid this forced break. Thus **even adaptively mixing
the palette's directions** requires at least

    N-(q+1)(n-1) = N-O_q(n)

batches. A fixed finite palette cannot guarantee subquadratic batch count.
The input family depends on the palette; q is fixed as n grows.

For the three standard directions, q=3 suffices. The tests check their
individual run counts and the more general forced-boundary argument for
several finite palettes. This remains an obstruction only to contiguous
straight-line batches drawn from a fixed palette. Input-dependent directions,
curved sets, transitive deductions and other algorithms are not ruled out.
The same construction itself suggests the missed direction i+qj=constant.

## 5. Charged evidence and reproduction

Run `python3 -m xy.sumset_runs` to reproduce `xy/results/sumset-runs.json`.
Verification includes 25,500 exact full-sort cases over small multisets,
7,879 exponential-search boundary checks, 39 distinct-sum row/column
obstruction cases, 78 rational perturbation checks, 36 three-direction
obstruction cases and finite-palette forced-boundary checks. All algorithm
paths, duplicate values and reversed inputs are exercised. Independent
full sorting supplies the comparison answer only in the test harness.

Representative deterministic counters at n=128, N=16,384:

| Input and mode | Output batches | Key comparisons | Heap slot writes |
|---|---:|---:|---:|
| Distinct antidiagonal family, row merge | 16,382 | 217,192 | 209,345 |
| Same input, certificate mode | 255 | 1,152 | 0 |
| Row-separated input, row merge | 128 | 3,841 | 1,405 |
| Same input, certificate mode | 128 | 1,023 | 0 |
| Uniform integer diagnostic, row merge | 16,281 | 222,970 | 219,961 |

These are operation counts, not timings or comparisons with optimized native
sorting. Every mode also writes all 16,384 outputs. Gap arithmetic/comparisons,
sum evaluations, axis-sort writes, threshold construction, staircase visits,
sequence descriptors, queue operations and gallop probes are recorded
separately. `total_key_comparisons` includes axis comparisons and constant-size
decorated-key comparisons; it excludes the separately recorded gap comparisons
and integer loop/index decisions. It is not a total-runtime scalar. The
analytic cost accounts for those stages and their linear bookkeeping.

The uniform integer diagnostic has nearly one row run per entry. On that
sample, galloping supplies little batching and the diagonal gap test fails.
No expected quadratic comparison-model bound follows from the experiments.

## 6. Relationship to known methods and next target

Continuation: [adaptive directions](sumset-adaptive-directions.md) now infers
one oblique direction, certifies it, and escapes the fixed-palette construction
on that input family. It also gives an explicit nearby family that this
candidate rule fails to certify. The bounds and obstruction above remain valid.

Galloping/exponential search is standard adaptive merging. See the primary
[CPython sorting design](https://github.com/python/cpython/blob/main/Objects/listsort.txt),
which attributes earlier exponential-search analysis to McIlroy, and
[Ghasemi et al., ICALP 2022](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2022.68)
for analysis of galloping in natural merge sorts. Multiway merging and its
memory-transfer costs are also established background; see
[Cawley Gelling et al., ALENEX 2023](https://www.wild-inter.net/publications/cawley-gelling-nebel-smith-wild-2023).
Those papers do not establish an arbitrary-X+Y quadratic algorithm.

The useful change here is a precise research target. A comparison-saving
catalog left every merge decision in place. Whole-run certificates can
remove that work on identifiable inputs, but fixed-direction batching has
the obstruction above. A further general improvement must find a richer
cheap certificate or show that shared relationships eliminate decisions even
when the emitted runs are short. Any candidate must charge discovery and
fallback costs, and be tested on the palette-dependent family as well as
generic and perturbed inputs. This is separate from the heap-inversion paper.
