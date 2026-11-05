# Shared differences: local repair and global rank aggregation

Status: restricted charged sampled pipeline; exact indexed comparison reuse
fails as specified. A shared gap order gives all global sum ranks through
colored precedence counts, including ties. Generic counting on arbitrary
balanced words can recover binary matrix multiplication; this is not a
matrix-multiplication reduction to X+Y. No improved general sorting bound.

Continuation: [whole-run certificates](sumset-run-certificates.md) implements
batched repair, proves its run-sensitive cost, and gives a restricted
quadratic certificate together with a fixed-direction batching obstruction.
The baseline and exact-query obstruction below remain valid.

## Results

`sumset_repair.py` constructs its own sampled thresholds, partitions all sums,
and sorts the buckets. It uses arbitrary numeric axes and no value-floor,
known probability law, pre-sorted answer, or oracle quantiles. Randomness
chooses array indices only. All output sums retain multiplicity, with ties
ordered by their sorted-axis index pair.

The proposed exact indexed-gap memoization yields no reuse across disjoint
buckets. This is a proved obstruction for that memoization scheme, not an
experimental lower bound for algorithms exploiting gap relationships.

A restricted positive example uses an arithmetic-progression gap catalog.
It reduces charged real-key comparisons to O(n^2), while the implementation
still has an O(n^2 log n) total-time upper bound. This illustrates why
comparison counts and algorithmic work must be reported separately.

Section 6 goes beyond comparing individual sums: it reconstructs every
global rank from one shared difference order. Sections 7-8 expose the
aggregation work and why replacing it with an unrestricted counting
primitive is itself a substantial algorithmic demand.

## 1. Complete threshold construction

Sort both input axes by merge sort. Draw m=n independent uniform Cartesian
index pairs with replacement and merge-sort those m sampled sum keys. These
are the thresholds; duplicates are allowed. Threshold construction costs
O(n log(n+1)) comparisons and time, including axis sorting, under the usual
unit-cost bounded-index sampling primitive.

Partition using a fresh staircase per threshold. It performs at most 2n key
comparisons per threshold and materializes each of N=n^2 decorated sums once.
Its cost is O(nm+N). The boundaries compare decorated keys (sum,i,j), so
numerically equal values may be split consistently without losing duplicates.

Within each bucket, the baseline uses merge sort. With loads b_k, total work
is O(n log(n+1)+nm+N+sum b_k log(b_k+1)). A cache dictionary is instrumentation;
removing it leaves the same answers. Expected constant-time dictionary access
is not used to assert a comparison-model time breakthrough.

## 2. Sample balance with no random-input assumption

Fix any input, and number its decorated sums by ranks 0,...,N-1. Two ranks
r<s with d=s-r lie in the same threshold bucket exactly when no sample rank
lies in [r,s-1]. This event has probability (1-d/N)^m. Consequently

    E[sum b_k^2] = N+2 sum_(d=1)^(N-1) (N-d)(1-d/N)^m
                <= N+2N^2/(m+1).

The inequality follows by bounding N-d by N and using the right-endpoint
Riemann sum for the decreasing function (1-u/N)^m on [0,N]. The expectation
is over the algorithm's sampled indices, not over input values.

For completeness, concavity of log, with weights b_k/N, gives

    sum b_k log(b_k+1) <= N log(1+sum b_k^2/N).

Applying Jensen again over the samples yields an expected repair upper bound
N log(2+2N/(m+1)). For m=n this is O(N log n), and classification costs O(N).
This does not guarantee all buckets have size n, nor improve the asymptotic
full-sorting bound. It supplies an implementable baseline with every stage
charged. The former discussion of independently selected exact quantiles is
not the implementation used here.

## 3. Why exact indexed-gap caching cannot cross buckets

An incomparable pair of sum entries has coordinates (a,d),(b,c), with a<b
and c<d. Its numerical comparison is equivalent to comparing

    X_b-X_a against Y_d-Y_c.

The canonical indexed query is (a,b,c,d). Conversely this query identifies
exactly that unordered pair of sum entries. If every sum entry belongs to
one bucket, this pair cannot occur as a repair comparison in two different
buckets. Thus exact indexed-gap cache hits across buckets are impossible.

Furthermore, the ordinary recursive merge sort used here never compares a
particular pair of entries twice: at their first meeting they are in opposite
children of one merge, and they remain in the same child of every ancestor
merge. During a single merge, at least one of the compared entries is removed
from the heads. Thus there are no exact query cache hits even within a bucket
for this implementation.

This does not preclude transitive deductions involving different gap queries,
repeated numerical gap values at different indices, or algorithms with
repeated queries. Discovering equal numeric gaps must itself be charged; an
index-keyed dictionary does not discover such equality.

Coordinate-wise comparable pairs can be ordered from the sorted-axis invariant
without a new numerical comparison. That is useful partial information, but
is already available in the sorted-matrix formulation.

## 4. Arithmetic-progression catalog: comparison savings versus time

Suppose X_i=x_0+i*a and Y_j=y_0+j*b with a,b>0. Every positive X gap is d*a
and every positive Y gap is e*b, for d,e in 1,...,n-1. Construct and sort
these 2(n-1) tagged gap values, assigning the same catalog rank to equal values.
This takes O(n log n) real comparisons with our merge-sort implementation;
validation of the progression property is also charged. An indexed gap query
then uses two catalog-rank lookups and integer comparisons. No value-floor or
real-number hashing is needed.

The complete sampled-threshold pipeline now uses O(n^2) real-key comparisons:
threshold classification dominates, and repair performs no new real-gap
comparisons. Nevertheless repair still executes one catalog query per
incomparable merge decision and may execute O(N log n) merge decisions and
moves. Catalog ranks do not eliminate that work. This establishes no new
worst-case running-time bound, including on arithmetic progressions.

In the n=128 arithmetic-progression diagnostic, charged comparisons fell from
204,807 to 29,091, but both modes executed 102,496 repair comparator calls.
These are deterministic operation counts on the recorded input, not timings
or an asymptotic lower bound. The count total combines unit-cost sum-key
comparisons with real-gap and validation comparisons. Integer rank comparisons,
lookups, comparator calls and output materialization must be read alongside
it; the scalar total is not a complete runtime model.

## 5. Verification and interpretation

Run `python3 -m xy.sumset_repair` to regenerate `xy/results/sumset-repair.json`.
There are 740 exhaustive small end-to-end cases (including negative values,
duplicates, unsorted axes and multiple seeds), plus 128 arithmetic-progression
catalog checks. Each is compared against an independently sorted decorated
Cartesian output. Diagnostics include uniform integer, arithmetic-progression,
separated and clustered inputs; both catalog and direct modes have identical
outputs and repair decision counts on the catalog-supported families.

This motivates **batched decisions or movement**, or genuinely different
comparisons linked by a cheap shared certificate. The continuation linked
above supplies the first run-sensitive bound and inexpensive certificates.
Exact query memoization is closed as a route for disjoint bucket repair.
A catalog alone solves only the numerical-comparison part. The sample-based
pipeline remains a baseline that charges its own front end.

Classical O(n^2) comparison bounds already show why reducing comparisons alone
is insufficient: [Lambert (1992)](https://www.sciencedirect.com/science/article/pii/030439759290089X)
and [Steiger and Streinu (1994 technical report)](https://archive.dimacs.rutgers.edu/TechnicalReports/abstracts/1994.sav/9411.abs)
provide relevant background. The mechanisms here are elementary; no novelty
or improved general X+Y algorithm is claimed.

## 6. An exact global transformation into a colored sequence

Unlike the local-chain certificates in the
[transformation note](sumset-order-transformations.md), this representation
retains the complete global order. Set N=n^2. For each ordered index pair
create a red event and a blue event with lexicographic keys

\[
A_{ik}=(X_i-X_k,\ i-k,\ 0),\qquad
B_{\ell j}=(Y_\ell-Y_j,\ 0,\ \ell-j).
\]

The red event's color is i and the blue event's color is j. Sort all 2N
events by these keys; at equality put red before blue. After sorting,
discard the keys and retain the sequence W of (type,color) pairs. Each
of the n red colors and n blue colors occurs exactly n times. This
section uses the supplied index labels; presorting the axes is unnecessary.

Define C(W)_{ij} as the number of pairs consisting of a blue-j event
followed, somewhere later in W, by a red-i event. Then

\[
\boxed{C(W)_{ij}=\operatorname{rank}(X_i+Y_j,i,j)}
\]

with zero-based rank in the full decorated sum order. Indeed,

\[
B_{\ell j}<A_{ik}
\iff (X_i+Y_j-X_k-Y_\ell,\ i-k,\ j-\ell)>_{\rm lex}(0,0,0).
\]

Equal red and blue keys can occur only when k=i and ell=j; the event-type
tie rule excludes this self-comparison. Thus every pair (k,ell) contributes
exactly when its decorated sum precedes (i,j). The argument permits
repeated axis entries and repeated numerical sums. The integer components
implement formal index perturbations: no epsilon value, numerical gap
estimate, real floor or approximate arithmetic is needed.

Once C is available, scatter (i,j) into output position C_ij in O(N) time.
The rank table is always a permutation of 0,...,N-1 for actual gap words.
The representation uses O(N) symbols of O(log n) bits; this is not a
bounded-generator realization of two replacement axes and does not
contradict the earlier coordinate obstruction.

**Construction is charged.** The reference implementation evaluates 2N
differences and comparison-sorts the events in O(N log(n+1)) time. It does
not first sort the output sums. But sorting the differences is itself a
sumset-related task, so that preprocessing has not become quadratic.
Even a fast decoder would not, by itself, remove this cost.

## 7. Why vector accumulation reintroduces cubic work

Scan W while maintaining the number b_j of preceding blue-j events. At a
red-i event, add the vector b to row i of C. There are N red events and
n entries per vector, so the dense implementation performs exactly n^3
scalar additions, after the event order has already been obtained.

Skipping zero entries does not change the worst-case exponent; in fact the
following lower bound applies to every input. Among the red keys there
are n(n-1)/2 keys lexicographically greater than zero: exactly one from
each unordered pair of distinct indices, because (X_i,i) are distinct.
Every blue color has the zero event B_jj. All of them precede every positive
red key. Hence each such red event has n nonzero vector components, giving
at least n^2(n-1)/2 scalar additions in this sparse implementation too.

At n=128, the implementation's sparse update counts are:

| Input | Sparse scalar additions | Dense scalar additions |
|---|---:|---:|
| X_i=Y_i=i | 1,739,392 | 2,097,152 |
| All numerical entries zero | 1,056,640 | 2,097,152 |
| Seeded irregular integer axes | 1,730,384 | 2,097,152 |

These are counts of this explicit procedure, not a lower bound on all
decoders or on sumset sorting. The all-zero example makes the distinction
especially clear: its answer is just index order.

## 8. Generic aggregation can recover a matrix product

Consider the more general problem of computing C(W) for any supplied
sequence with exactly n occurrences of each red/blue color. It is tempting
to replace the vector updates by a generic O(N)-time batch routine. Such
a routine would also multiply two n-by-n binary matrices over the integers
in O(n^2) time.

Here is a direct reduction. Given binary matrices P,Q, for each k let R_k
contain one red-i event when P_ik=1 and let B_k contain one blue-j event
when Q_kj=1. Construct two words, differing only in the order within blocks:

\[
W^+=B_0R_0B_1R_1\cdots B_{n-1}R_{n-1},\qquad
W^-=R_0B_0R_1B_1\cdots R_{n-1}B_{n-1}.
\]

Pad both with red events at the beginning and blue events at the end until
each type/color occurs n times. This padding contributes zero counted
pairs. A red event in block k sees the same earlier blocks in both words;
only blue events in its own block differ. Therefore

\[
\boxed{C(W^+)-C(W^-)=PQ.}
\]

Both words have length exactly 2n^2. Construction, padding and subtraction
cost O(n^2). Thus two calls to an O(n^2) generic aggregator would give exact
binary matrix multiplication in O(n^2), and Boolean multiplication by
testing the product entries for positivity. This is an implication, not
a claim that quadratic matrix multiplication is impossible.

**This is not a lower bound or hardness reduction for X+Y.** The two words
need not be realizable as gap orders of any axes. For P=Q=the all-ones
matrix, the two count tables are constant, respectively n(n+1)/2 and
n(n-1)/2 in every entry. For n>1 neither is a permutation of the sum ranks.
That explicitly rules out their being actual gap words. A decoder exploiting
the translated-gap structure remains outside this generic implication.

### What a straightforward matrix-product batching argument buys

Divide a word of length O(n^2) into t=O(n^2/s) chunks of at most s events.
Let A_it count red-i events in chunk t, let B_tj count blue-j events before
that chunk, and let F_ij count pairs contained in one chunk. Then

\[
C(W)=AB+F.
\]

Direct within-chunk enumeration costs O(n^2 s). The matrices have dimensions
n-by-t and t-by-n. Suppose square integer matrix multiplication on the
relevant O(log n)-bit data takes O(n^omega) time, for an admissible exponent
2<=omega<=3 in the specified arithmetic model. Padding and grouping at most
n chunks per square product gives

\[
O(n^2s+n^{\omega+1}/s)
\]

total time for 1<=s<=n, including the O(nt+n^2) factor construction and
accumulation. Taking s near n^((omega-1)/2) gives
O(n^((omega+3)/2)). This elementary batching bound is superquadratic even
if omega=2; it does not improve on comparison sorting of the original
sumset. It is not claimed optimal for generic colored sequences.
An exponent infimum need not be attained; the statement uses any actual
available multiplication bound and inherits its arithmetic/bit model.

The proof can process at most n chunks at a time with O(n^2) storage outside
the chosen multiplication routine; its workspace must be added separately.
The verification helper materializes its factors on small cases and uses
ordinary multiplication to check the identity; it does not implement fast
matrix multiplication or that memory optimization.

## 9. Attribution, verification and the remaining obligation

The rearrangement of sums into differences is Fredman's classical trick;
see the primary discussion in Grønlund and Pettie,
[*Threesomes, Degenerates, and Love Triangles*, Sections 2 and 4](https://arxiv.org/pdf/1404.0799).
Prefix counting and the two-word reduction above are elementary. Novelty
has not been established for this formulation or these bounds.
Related matrix-product methods for dominance are discussed by Gold and
Sharir, [ISAAC 2017](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ISAAC.2017.39).
Their dominance product compares matching coordinates; C here counts all
cross-occurrence pairs. They are not being identified as the same problem.
Only the definition and abstract of that paper were used; its bounds are
not imported into our proof.

`python3 -m xy.sumset_gap_aggregation --verify` checks 7,380 exhaustive
rank cases with ties and unsorted labels, 53 additional exact rational or
quadratic-field cases, 380 binary-product reductions, 32 chunk factorizations,
and explicit nonrealizable word pairs. See the
[exact results](../results/sumset-gap-aggregation.json).
All reference outputs are computed only in verification, not supplied to
the rank algorithm. The new script is a cubic reference algorithm and
reduction checker, not a sorting speedup.

The global information is sufficient; two algorithmic obligations remain:
construct the necessary shared order within the desired budget, and
decode its **realizable translated-gap** sequences without the cubic
vector scan. Generic word aggregation is a strictly broader proposed
primitive and already contains the binary-product reduction above.
