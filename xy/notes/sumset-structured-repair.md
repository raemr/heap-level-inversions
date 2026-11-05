# Structured repair: a complete pipeline and an exact reuse obstruction

Status: Restricted charged sampled pipeline; exact indexed comparison reuse fails as specified.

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
