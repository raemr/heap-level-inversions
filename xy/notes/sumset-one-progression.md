# Arbitrary X plus one arithmetic progression in quadratic total time

Status: Elementary proved quadratic full sorting for arbitrary X plus one arithmetic axis.

## Statement and scope

Let X and Y be nonempty real arrays of equal length n, with the sorted Y an
arithmetic progression, including the constant case. There is a deterministic
algorithm that sorts all N=n^2 labeled sums in O(N) total time and O(n)
auxiliary space beyond the output. It uses exact comparisons, real arithmetic,
and bounded integer indices; it does not assume unit-cost floor on real values,
a bounded numerical range, or a distribution for X. Ties use (sum,i,j), with
indices referring to the sorted axes.

More generally, given sorted X of length m and a sorted progression of length
L, the streaming core uses

    O(m L + m log(m L+1)) time and O(m) auxiliary space.

Sorting the axes and validating the progression are included in the public
equal-length result. The rectangular bound will matter when merging several
short progression pieces. `sumset_one_progression.py` implements both cases.

This subsumes every two-arithmetic-axis example in the preceding direction
notes, including the family that their one-candidate rule rejects. It does
not subsume arbitrary non-arithmetic axes. The general full-sorting problem
remains separate.

## 1. Bound the integer search without bounding the input values

Write the progression as Y_j=y_0+j*d. If d=0, output each sorted X value with
all Y entries, in original-index order; this takes O(m L). Assume d>0 below.

Split sorted X whenever two consecutive values differ by at least L*d.
At such a split, the smallest sum in the right cluster exceeds the largest
in the left cluster by at least d. Therefore cluster outputs concatenate in
sorted order; they need no merge.

For a cluster of size s with origin o equal to its first value, consecutive
X gaps are less than L*d. Thus its last offset satisfies

    X_last-o < (s-1)*L*d               (s>1).

For each row i in the cluster, find the unique integer k_i with

    k_i*d <= X_i-o < (k_i+1)*d.

A binary search with lower bound 0 and excluded upper bound s*L finds k_i
in O(log(s L+1)) exact comparisons against integer multiples of d. No quotient
or real-valued floor is evaluated. The upper bound is valid even for huge
positive or negative inputs because the origin is local to the cluster.
For s=1, the only offset and quotient are zero.

Set r_i=X_i-o-k_i*d, so 0<=r_i<d. Sort the s pairs (r_i,i) once. The second
coordinate fixes numerical ties in the desired decorated order.

## 2. Reuse one order throughout a cluster

Every sum has the form

    X_i+Y_j = o+y_0+(k_i+j)*d+r_i.

Call ell=k_i+j its level. Smaller levels precede larger levels because their
remainders lie in [0,d). Within any one level, all active rows have exactly
the same ordering by (r_i,i). Row i is active for precisely the consecutive
levels k_i,...,k_i+L-1, contributing one output per level.

The quotients k_i are nondecreasing in the sorted-X order. The starts k_i and
ends k_i+L can therefore be processed with two monotonically advancing
pointers. No event sort or per-output priority queue is needed.

Maintain the active subset of the fixed remainder ranks. A binary indexed
tree supports insertion-predecessor lookup and membership updates in O(log s).
A doubly linked list in rank order supports traversal in O(number active).
Each row is inserted once and removed at most once; expired rows are removed
before starting the next level. Every traversal step emits exactly one sum.

The code records the tree operations and link writes as integer bookkeeping;
they are not silently counted as free comparison savings. This is a standard
data-structure combination, not a new priority queue.

## 3. Complete cost proof

For s>1, the cluster bound gives k_last<(s-1)L. For s=1, k_last=0. Therefore
the number of scanned levels, k_last+L, is at most s L in all cases, including
empty levels. Summing over clusters gives at most m L level visits.

The costs across all clusters are:

| Stage | Total work |
|---|---|
| Split sorted X | O(m) |
| Bounded quotient searches | O(m log(m L+1)) |
| Sort remainder ranks | O(m log(m+1)) |
| Initialize and update active subsets | O(m log(m+1)) |
| Scan levels, including empty levels | At most m L visits |
| Traverse active lists and emit sums | Exactly m L entries |

The resulting core bound is O(m L+m log(m L+1)). At m=L=n, preprocessing is
O(n log(n+1)) and emission is n^2, giving O(n^2) total time. Sorting unsorted
axes adds only O(n log(n+1)); validating constant gaps adds O(n).

The implementation holds the sorted axes, one cluster's quotient/remainder
arrays, its binary indexed tree and linked lists. These use O(n) auxiliary
space in the equal-length case. The generator can be consumed incrementally;
the public wrapper retains the O(n^2) output for reproducible checks.

## 4. Evidence and reproduction

Run `python3 -m xy.sumset_one_progression` to regenerate
`xy/results/sumset-one-progression.json`.

Checks cover 5,532 exact full-sort inputs with negative values, duplicates,
rational steps, constant Y, unsorted inputs and widely separated X values;
120 rectangular instances; rejection of three invalid progressions; and
8,320 independent active-set operations compared against a Python set sorted
by rank. The full-sort answers are compared against direct sorting of every
decorated Cartesian sum. The bound on scanned levels is checked independently
of the result order.

Representative counts at n=128, with 16,384 output entries in every case:

| Input | Value comparisons | Levels visited | Active insertions | Tree search/update steps |
|---|---:|---:|---:|---:|
| Irregular rational X | 3,194 | 6,035 | 128 | 1,279 |
| X separated by gaps near 10^30 | 2,047 | 16,384 | 128 | 128 |
| Duplicate-rich X | 3,732 | 129 | 128 | 2,391 |
| Earlier oblique-rule failure family | 3,679 | 164 | 128 | 2,611 |

These are charged operation counts, not timings. The JSON also records sorting
writes, numeric products/subtractions, active-list link writes, traversals and
output writes. `total_value_comparisons` excludes the separately recorded
integer tree/index operations; it is not a complete scalar runtime metric.

## 5. Prior art and continuations

Remainder grouping, comparison sorting, event sweeps and linked lists are
standard. The dynamic membership structure is the binary indexed tree of
[Fenwick (1994)](https://doi.org/10.1002/spe.4380240306), paired here with a
linked list to avoid scanning inactive ranks. Classical quadratic-comparison
X+Y algorithms, such as [Lambert (1992)](https://www.sciencedirect.com/science/article/pii/030439759290089X),
explain why total bookkeeping is the relevant distinction.

A targeted search for sorting X+Y with one arithmetic input and merging
equal-step progressions did not locate a source establishing priority for
this exact presentation. That is insufficient to claim novelty; the theorem
is an elementary restricted-case construction and is used as a stepping stone.

[Progression covers](sumset-progression-cover.md) now charge the total cost
of generating and merging r pieces, obtaining O(n^2 log(r+1)).
[The stability investigation](sumset-progression-stability.md) supplies a
margin certificate, cubic pair-reversal examples, and smooth tiny
perturbations that force a linear number of exact pieces. These resolve
specific extension questions while leaving general quadratic sorting open.
