# Sorting an integer axis with a linear real drift

Status: proved restricted O_p(n^2) full sorting in an exact-real-arithmetic RAM with bounded integer indexing; supplied integer coordinates; novelty unestablished.

## 1. Question, statement and model

When can one real axis be reduced to bounded integer keys plus errors whose
sumset is already easy to sort? The result here answers this for a supplied
axis

\[
Y_j=A_j+\alpha j,\qquad 0\leq j<n,
\]

where the A_j are integers in [0,n^p], p>=1 is fixed, and alpha is a real
number in [0,2]. X contains n arbitrary real numbers. No convexity or ordering
of A is required.

**Theorem.** All n^2 labelled sums can be sorted deterministically in
O_p(n^2) time and space, including preprocessing, in the model below. The
output order is (sum, sorted-X index, sorted-Y index), including all ties.

The model allows unit-cost exact real arithmetic and comparisons, bounded
integer arithmetic and random access by integer array indices. In particular,
stable counting sort on base-n digits is an allowed operation and its work is
charged. The algorithm is **not restricted to comparing original sum keys**.
No arbitrary real-floor operation or conversion of arbitrary real keys into
machine words is assumed. Digits are found by bounded searches on O(n) input
coordinates; output digits are formed by addition and carry.

This is not a bit-complexity theorem or a claim about fixed-precision floating
point. The implementation uses exact rational numbers and Q(sqrt(2)); the
proof applies to arbitrary exact real X and alpha in the stated model. The
supplied coordinates and fixed p are essential promises, not free outputs of
a representation-discovery algorithm. The case n=1 is immediate.

## 2. Compute the approximation in O(n log n)

For m=0,...,n, find z_m=floor(m alpha) by binary search on integers 0,...,2n,
then sort f_m=m alpha-z_m. The n adjacent gaps sum to less than 1, so one has
size at most 1/n. If u<v are its original indices, put q=v-u and a=z_v-z_u.
Then

\[
1\le q\le n,\quad 0\le a\le 2n,\quad
\delta=\alpha-a/q,\quad |\delta|\le\frac1{qn}.
\]

Every search and the sorting step cost O(n log(n+1)) altogether. Repeated
fractional parts simply give delta=0. No approximation oracle or number
theoretic assumption on alpha is used.

## 3. Separate the integer coordinates and the exact errors

Put d=1/q, B_j=q A_j+a j, B_min=min B, L=max B-B_min, and
e_min=min(0,delta(n-1)). Then

\[
Y_j=B_{\min}d+e_{\min}+(B_j-B_{\min})d+e_j,
\qquad e_j=\delta j-e_{\min}\in[0,d).
\]

The upper bound is strict since (n-1)|delta|<d. The errors form an exact
arithmetic progression, possibly decreasing or constant; no error is dropped.
Also L<=n^(p+1)+2n^2. This combination of bounded integer coordinates and
sortable errors, rather than convexity of the original axis, is the useful
property.

Sort X and split it at consecutive gaps at least (L+1)d. Since span(Y)<(L+1)d,
different clusters have strictly separated output ranges. For a cluster of
s rows with first value o, bounded binary searches give

\[
X_i-o=Q_i d+r_i,\qquad 0\le r_i<d,\qquad 0\le Q_i<s(L+1).
\]

For s>1 the sharper span bound is (s-1)(L+1)d; for s=1 the quotient is zero.
Thus unbounded magnitudes or separations in X do not create unbounded integer
keys inside a cluster. The searches cost O_p(n log(n+1)) across all clusters.

## 4. Sort and normalize the remainders

The [arithmetic-progression sorter](sumset-one-progression.md) sorts the sn
values t_ij=r_i+e_j in O(sn+s log(sn+1)) work for this cluster. Each lies in
[0,2d). Split that sorted stream at d, subtract d from the second list, and
merge the two numerically sorted lists. This takes O(sn) and yields

\[
t_{ij}=c_{ij}d+f_{ij},\quad c_{ij}\in\{0,1\},\quad 0\le f_{ij}<d.
\]

Assign every distinct f its rank R among this cluster's remainders. The ranks
are in [0,sn-1]. Consequently

\[
X_i+Y_j=o+B_{\min}d+e_{\min}+K_{ij}d+f_{ij},\qquad
K_{ij}=Q_i+B_j-B_{\min}+c_{ij}.
\]

Full decorated order is exactly (K_ij,R_ij,i,rank_Y(j)). The progression
sorter's own tie convention need not match the final one: the explicit last
two coordinates restore it. This covers equal sums involving different rows
and different normalization bins.

## 5. Charge the integer sorting as well

K<=s(L+1)<=n^(p+2)+2n^3+n<n^(p+4) for n>=2, so K needs p+4 base-n digits.
R needs two digits; each row and sorted-column index needs one. Precompute
the digits of the O(n) Q_i and B_j-B_min by bounded searches. Make each K's
digits by digitwise addition and a carry, and increment a two-digit counter
when a new remainder rank appears. No per-output logarithmic search is used.

Stable LSD radix sort the p+8 digits of the full key. Each pass on a cluster
costs O(sn+n), including initializing its n-entry counting array. There are
at most n clusters, so all passes cost O_p(n^2). The progression sorts cost
O(n^2+n log n) in total; input sorting, approximation and coordinate searches
cost O_p(n log n). This proves the full time bound. Storing one cluster's
records and its constant number of digits gives O_p(n^2) space.

The radix step is classical. The content of this restricted construction is
the reduction to its bounded keys and correctly ordered remainders. A count
of real comparisons alone would omit material work.

## 6. Scope and research significance

The example A_j=j^2, alpha=sqrt(2) is covered. For n>=3, its axis has no affine
integer lattice: Y_2/Y_1=2 sqrt(2) is irrational. A three-term progression
would require both 2j=i+k and 2j^2=i^2+k^2, forcing i=k. Its normalized chord
error is Theta(n). Those facts exclude three earlier sufficient conditions;
they were never evidence that the family was computationally hard.

The progression appears in the exact errors after rational approximation.
Resolving this self-selected example establishes the restricted theorem,
not progress in the worst-case complexity of unrestricted real X+Y sorting.
The stronger representation statement is what a reviewer should assess.

For fixed n and p, even allowing permutation, translation and positive
scaling, these axes lie in a finite union of subspaces spanned by
(1,A,(0,...,n-1)), of dimension at most three; hence they have measure zero
in R^n for n>3. This is a scope observation, not a computational lower bound,
and does not rule out transformations that preserve order without preserving
the original values.

The next research question is whether a **discoverable** decomposition into
bounded integer coordinates and tractable errors yields a useful broader
class, with both discovery and residual sorting charged. Bounded coordinates
alone supply no improvement: choosing d>span(Y) puts every coordinate at zero
and leaves the original sorting problem in the errors. An extension to
supplied A_j+alpha B_j would expand this structural theorem; it would not by
itself justify a claim about unrestricted X+Y. Prior-art assessment comes
before presenting another such extension as a significant advance.

## 7. Literature boundary

- Michael L. Fredman, *How good is the information theory bound in sorting?*,
  Theoretical Computer Science 1(4), 355–361 (1976),
  [DOI](https://doi.org/10.1016/0304-3975(76)90078-5). Quadratic comparison
  bounds for general X+Y do not supply quadratic total time.
- Jean-Luc Lambert, *Sorting the sums (x_i+y_j) in O(n^2) comparisons*,
  Theoretical Computer Science 103(1), 137–141 (1992),
  [DOI](https://doi.org/10.1016/0304-3975(92)90089-X). Explicit comparison
  efficiency likewise must be distinguished from the bookkeeping cost.
- [Open Problems Project, Problem 41](https://topp.openproblem.net/p41)
  records the general question and its classical references. It is a problem
  statement and bibliography, not evidence that this restricted theorem is new.
- Demaine, Ku and Solomon, MIT 6.006 (2020),
  [Recitation 5](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-spring-2020/cda4cc0c0e626bfbd30bc15fb78c3994_MIT6_006S20_r05.pdf),
  for stable counting/radix sorting and the polynomial-integer-range bound.

Pigeonhole approximation and radix sorting are classical. The targeted search
so far did not identify this precise reduction in a primary source; this is
not an exhaustive prior-art review and establishes no priority. The missing
novelty work concerns the full reduction, not the novelty of its ingredients.

## 8. Reproduction

```sh
python3 -m xy.sumset_quadratic_axis --verify
```

[Implementation](../sumset_quadratic_axis.py) and
[deterministic results](../results/sumset-quadratic-axis.json): 596 full-sort
cases, 1,290 algebra checks, 567 approximation checks, and eight invalid-input
rejections; diagnostics run through n=128. Production Q(sqrt(2)) comparisons
use sign cases and squaring. The independent order oracle uses rational
enclosures of sqrt(2) obtained by integer square root. Tests include both
signs of approximation error, zero error, repeated sums, tiny gaps, huge X,
nonmonotone integer offsets and Pell near-cancellations. Finite checks support
the implementation; Sections 2–5 establish the general bound.
