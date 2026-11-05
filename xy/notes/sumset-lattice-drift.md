# Sorting an integer axis with a linear real drift

Status: proved restricted O_p(n^2) full sorting; O_p(n log(n+1)) discovery when the useful order is supplied, and O_p(n^2) discovery from an unordered axis when the positive scale is supplied. Jointly unknown scale and order remain open. Exact-real-arithmetic RAM with bounded integer indexing; novelty unestablished.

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

This fits the real RAM defined in Fischer's Section 2 (reference below):
word-sized integers coexist with exact real cells, with no arbitrary
real-to-integer conversion. For fixed p our integers need O_p(log n) bits,
or O_p(1) words. Using bounded integer indexing is therefore not, by itself,
a departure from that standard real RAM. It is a departure from an algorithm
allowed only to compare original sum keys.

This is not a bit-complexity theorem or a claim about fixed-precision floating
point. The implementation uses exact rational numbers and Q(sqrt(2)); the
proof applies to arbitrary exact real X and alpha in the stated model.
Sections 2–5 initially take the coordinates as supplied. Section 6 removes
that assumption, and also discovers translation and positive scale, for
axes satisfying a fixed polynomial bound in their **given index order**.
Section 7 instead supplies only the positive scale and discovers the order.
The case n=1 is immediate.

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

## 6. Discover the certificate from Y

Fix p>=1 and B=n^p. Suppose the supplied sequence admits

\[
Y_j=\tau+d(A_j+\alpha j),\qquad
d>0,\quad A_j\in\{0,\ldots,B\},\quad 0\le\alpha\le2.
\tag{6.1}
\]

None of tau, d, A or alpha is supplied. The order of the sequence is supplied;
we do not search for a permutation making (6.1) hold.

**Discovery theorem.** In O_p(n log(n+1)) time and O(n) space, the algorithm
below either rejects or returns an exact representation

\[
Y_j=\tau'+g(A'_j+\alpha'j),\qquad
g>0,\quad 0\le\alpha'<1,\quad
A'_j\in\{0,\ldots,B+2(n-1)\}.
\tag{6.2}
\]

It always terminates, including on arbitrary real inputs, and never rejects
an input satisfying (6.1). Acceptance certifies (6.2), **not membership with
the original bound B**. Rejection rules out (6.1) in this order only.

### 6.1 Remove translation and drift

Compute C_j=Y_{j+2}-2Y_{j+1}+Y_j and H=max |C_j|, taking H=0 if n<=2. Under (6.1),
C_j=d c_j where c_j are integers with |c_j|<=2B. If H=0 the axis is an
arithmetic progression. A positive step uses A'_j=j, a negative step uses
A'_j=n-1-j, and a constant axis uses all zeros; choose g and tau' accordingly
and alpha'=0. This includes n<=2.

For H>0, any representation (6.1) has

\[
d\ge\varepsilon:=H/(2B).
\tag{6.3}
\]

Starting with g=H, fold Euclid's algorithm over the nonzero |C_j|. In each
pair arrange a>=b. If b=0, finish the pair. If 0<b<epsilon, reject. Otherwise
find q=floor(a/b) by binary search among 0,...,2B and replace (a,b) by
(b,a-qb). Every such search is bounded because a<=H and b>=epsilon; no
real-floor operation is used.

Real division and multiplication of a real by a bounded integer are allowed
operations here; the search removes only the need for a real-floor primitive.

Under (6.1), every nonzero remainder is an integer multiple of d and hence
at least epsilon. Thus rejection at this cutoff is impossible. On success,
the final g divides all C_j in the integer-multiple sense. Under (6.1) it is
d times the positive integer gcd k of the c_j, so g=dk with k>=1.

### 6.2 Termination and the sharper amortized cost

Euclidean remainders decrease by at least a factor two every two steps.
For a completed pair changing the common unit from g_old to g_new, there
are at most 2+2 log_2(g_old/g_new) divisions: the first smaller operand is
at most g_old, and the final nonzero operand is g_new. Summing this inequality
over pairs telescopes. A final rejected pair has the analogous bound with
epsilon in place of g_new. Consequently there are O(n+log B) divisions in
total, since H/epsilon=2B. This also proves finite termination for
incommensurable real inputs; unrestricted Euclid need not terminate there.

Each bounded quotient search costs O(log B), so the fold costs
O(n log B+log^2 B). The O(n) remaining bounded searches below cost O(n log B).
For fixed p, B=n^p and log(n+1)=O(n), this is O_p(n log(n+1)). A separate
O(log B) bound on each pair would unnecessarily lose another logarithm.

### 6.3 Integrate the integer curvatures

Recover k_j=C_j/g as signed integers by bounded searches in [-2B,2B].
Their exact equalities are invariants, enforced by assertions: every completed
Euclidean pair ends at zero, and every later unit divides each earlier unit.
They are not additional rejection branches. Put beta=(Y_1-Y_0)/g.
Reject if |beta|>B+2. Otherwise
compute ell=floor(beta) by a bounded search and set alpha'=beta-ell.
Starting with Z_0=Z_1=0, integrate twice:

\[
Z_{j+2}=k_j+2Z_{j+1}-Z_j,\qquad
R_j=Z_j+\ell j.
\]

Matching the first two values and all second differences gives
Y_j=Y_0+g(R_j+alpha' j). Put m=min R, A'_j=R_j-m and tau'=Y_0+gm.
Reject if max R-min R>B+2(n-1); otherwise check (6.2) at every index.

To prove these rejections cannot discard a promised input, use g=dk:

\[
\beta=(A_1-A_0+\alpha)/k,\qquad
R_j-R_l=(A_j-A_l)/k+(\alpha/k-\alpha')(j-l).
\tag{6.4}
\]

The first identity gives |beta|<=B+2. In the second,
|alpha/k-alpha'|<=2, proving the stated span bound. Intermediate Z and R
are O(B n^2), since |k_j|<=2B; their integer word costs stay within the model.
The final forward identities are likewise assertions implied by the two
initial values and the recovered second differences. They certify every
accepted input, independently of whether it originally satisfied (6.1).

The relaxed acceptance is real: at n=4, p=1, Y=(6,5,0,0) is accepted with
coordinates (6,5,0,0), although no bound-4 representation exists. Its
curvatures -4 and 5 force d=1/k for a positive integer k, and its endpoint
drop would require A_0-A_3=6k+3alpha>=6. Conversely, a tiny exact perturbation
can cause rejection: Y=(0,0,1,3+10^-100) has curvatures 1 and 1+10^-100,
whose Euclidean remainder falls below the required cutoff. This is an exact
certificate detector, not a robust approximate-lattice fit.

### 6.4 Full sorting, including discovery and failure

For n>=2, B+2(n-1)<=n^(p+2). Apply Sections 2–5 with exponent p+2 to X/g and
A'_j+alpha'j, then multiply each output by g and add tau'. Since g>0, sorted
indices and all ties are preserved. The full accepted path costs O_p(n^2)
time and space, including discovery, input sorting and output reconstruction.
If discovery rejects, ordinary comparison sorting of the n^2 decorated sums
costs O(n^2 log(n+1)). Thus the wrapper always returns the correct answer;
only the restricted class receives the quadratic guarantee.

## 7. Unordered discovery with supplied scale

Fix p>=1, B=n^p and a supplied d>0. The input is an unordered multiset of n
real values, and the promise is that some permutation pi satisfies

\[
Y_{\pi(j)}=\tau+d(A_j+\alpha j),\qquad
0\le A_j\le B,\quad A_j\in\mathbb Z,\quad 0\le\alpha\le2.
\tag{7.1}
\]

**Known-scale unordered theorem.** There is a deterministic O_p(n^2)-time,
O(n)-space detector which always accepts (7.1), irrespective of the input
order. Every acceptance gives an explicitly verified permutation and
representation with this same scale d, drift h in [0,1), and nonnegative
integer coordinates bounded by B+3(n-1). Rejection is conclusive for (7.1)
at the supplied scale. Acceptance again permits a relaxed coordinate bound;
it is not an exact membership test at B. Composing with Sections 2–5 sorts
all labelled X+Y in O_p(n^2) total time for any accepted Y and arbitrary X.

### 7.1 Reduce to an unordered rotation orbit

Put M=B+2(n-1). Reject if span(Y)>dM. Otherwise, with y_*=min Y, recover

\[
z_i=(Y_i-y_*)/d=q_i+r_i,\qquad
q_i\in\{0,\ldots,M\},\quad 0\le r_i<1,
\tag{7.2}
\]

using bounded binary searches. Sort the residues, grouping equal values and
retaining their occurrence indices. Let R be the sorted distinct residues,
q=|R|<=n, and c(r) their positive integer multiplicities. The notation q here
counts distinct residues; q_i are the integer parts in (7.2).

Under (7.1), the residue multiset is an orbit

\[
\{\!\{s+jh\pmod1:0\le j<n\}\!\},\qquad h=\alpha\pmod1.
\tag{7.3}
\]

The circle is the additive group R/Z, represented by [0,1). We use only
addition, comparison and subtraction of 1 on values in [0,2), so these
modular operations do not require an arbitrary floor oracle.

Choose any support anchor a (the implementation uses its minimum). Try the
q candidates h=(r-a) mod 1 for r in R, including zero. If (7.3) has h!=0,
an occurrence of a has a neighbor in the orbit, either forward or backward.
Thus either its true h or -h is among these candidates. Reversing an orbit
preserves its multiset. If the true h is zero, the zero candidate suffices.
This proves candidate completeness without guessing the first element or
enumerating permutations.

### 7.2 Test each rotation in linear time

For a candidate h, translate the sorted support R by h modulo 1. Its order
is a cyclic rotation of the original order, found by one scan. Merge the
translated list with R to construct the partial successor map

\[
T_h(r)=r+h\pmod1\quad\text{when this point belongs to }R.
\]

This takes O(q) operations, without hashing real values or sorting anew.
Translation is injective, so every support point has at most one predecessor.
Extend c to be zero outside R and compute the positive multiplicity defect

\[
D_h=\sum_{r\in R}\max\{c(r)-c(r-h),0\}.
\tag{7.4}
\]

Let mathcal T_h mu denote translation of a counting measure on the **whole
circle**, including mass translated outside R; it is not the partial
successor map above. For a true consecutive orbit the exact identity is

\[
\mu-\mathcal T_h\mu=\delta_s-\delta_{s+nh}.
\tag{7.5}
\]

Consequently D_h is either zero or one. If it exceeds one, reject this
candidate. If it is one, the unique point with positive defect is the only
possible start. If zero, choose the anchor as start.

Now actually follow the successor map for n visits, consuming one unused
input occurrence per visit. Reject this candidate if a successor is missing
before the last visit or an occurrence count is exhausted. Accept the
candidate only after consuming all n occurrences. A successful traversal
is an explicit permutation witnessing (7.3), so this test is sound.

To see completeness in the zero-defect case, for a true orbit (7.5) implies
s+nh=s. Its step has finite order t dividing n, its support is one t-cycle,
and every point has the same multiplicity n/t. Any support point is a valid
start. When the defect is one, starting at the endpoint furnished by (7.5)
reconstructs the original orbit, including repeated visits.

**The traversal cannot be omitted.** At step h=1/2, support
{0,1/5,2/5,1/2,7/10} with all multiplicities one has D_h=1. It consists of
two complete two-cycles and the isolated point 2/5. The forced-start
traversal stops after that isolated point and correctly rejects this step.
This is a counterexample to the defect-only test, not a lower bound on
recognition or sorting.

### 7.3 Lift the orbit back to bounded integer coordinates

Let pi be a successful traversal, s its first residue and h its step.
Generate the integers w_j=floor(s+jh) incrementally: each new step has at
most one carry since 0<=h<1. Then

\[
z_{\pi(j)}=(q_{\pi(j)}-w_j)+s+jh.
\]

Set b_j=q_{pi(j)}-w_j, m=min b_j, A'_j=b_j-m, and
tau'=y_*+d(s+m). This gives the exact identity

\[
Y_{\pi(j)}=\tau'+d(A'_j+hj).
\tag{7.6}
\]

Since 0<=q_i<=M and 0<=w_j<=j<=n-1,

\[
0\le A'_j\le M+n-1=B+3(n-1)\le n^{p+2}\quad(n\ge2).
\tag{7.7}
\]

The case n=1 is immediate. The implementation checks all identities in
(7.6). It makes no attempt to recover the unique original parameters, which
need not exist; any certificate with the stated bounds is sufficient.

For example, with n=4, B=4 and d=1, the multiset (0,0,0,10) is accepted,
with coordinate span 10<=B+3(n-1). It has no original bound-4 representation:
in any index order the entry 10 has a neighboring zero, whereas a consecutive
difference under (7.1) has magnitude at most B+2=6. This explicitly separates
the promised completeness result from exact recognition at the original B.

### 7.4 Charge discovery and sorting

Bounded quotients and residue sorting take O_p(n log(n+1)). Each of q<=n
candidates costs O(q+n): build its translation map, scan the defect and
perform at most n visits. Total discovery is O_p(n^2), with O(n) auxiliary
storage reused across candidates. The lift takes O(n). Sections 2–5 then
sort X/d plus the reconstructed coordinates with exponent p+2 in O_p(n^2),
and rescaling outputs takes O(n^2). Numeric sorted-axis labels, including
ties, are preserved by the positive affine change of values.

This removes supplied ordering **at known scale**. The two detectors are
complementary: Section 6 discovers scale from ordered second differences;
Section 7 discovers order using a supplied scale. They do not compose into
an algorithm with neither supplied. A comparison-sort fallback always
returns correct output when a certificate is rejected, at O(n^2 log(n+1)).

## 8. Scope and research significance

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

Section 6 removes the requirement that the representation be handed to the
algorithm in a useful order; Section 7 removes that ordering assumption
when d is supplied. Neither changes the finite-dimensional scope observation
above or provides robustness to noise. Sorting Y first may destroy the
linear-drift relation needed by Section 6. Recovering a suitable scale and
permutation jointly within a quadratic budget remains open here.

In particular, treating a scale candidate as free would hide the remaining
problem. Trying k scales independently by Section 7 costs O_p(k n^2), not
O_p(n^2). The present argument supplies neither a constant-size complete
candidate list nor a way to share enough work across candidates. Failure of
an individual candidate does not rule out the promise at another scale.

The quadratic bound for known-scale recognition is only an upper bound;
we do not claim it is tight. Rotation-gap structure may reduce its cost,
but a complete faster detector would need to handle rational cycles and
repeated residues as well as irrational rotations. It would not by itself
settle unknown-scale discovery or improve the quadratic output cost.

Bounded coordinates alone supply no improvement: choosing d>span(Y) puts
every coordinate at zero and leaves the original sorting problem in the
errors. The remaining questions are whether a less restrictive error class
can both be discovered and sorted cheaply, and whether this exact restricted
reduction is already implicit in prior work. An extension to supplied
A_j+alpha B_j alone would not resolve either issue.

## 9. Literature boundary and novelty assessment

The assessment below records what was inspected on November 4–5, 2026.
It is a bounded literature check, not a priority claim.

| Primary source and inspected portion | Established ingredient or nearby result | Boundary relative to this note |
|---|---|---|
| Harper, Payne, Savage and Straus (1975), *Sorting X+Y*, Sections 5–6, author-uploaded full text | Histogram/convolution approach for bounded integer inputs; emitting all numeric sums takes quadratic time | Both axes have bounded integer range; it does not give this arbitrary-real-X, drifting-Y reduction or labelled-pair bookkeeping |
| Fischer (2025), *Sumsets, 3SUM, Subset Sum: Now for Real!*, Theorem 1.1 and Sections 2–3 | Las Vegas computation of the distinct real sumset in soft-O(output size); exact real RAM plus integer words | Randomization, hidden logarithms and distinct-set output differ from deterministic strict-quadratic ordering of all labelled pairs; its model does support our bounded integer operations |
| Eisermann (2009), *Bimonotone Enumeration*, Theorem 1 and Sections 2–4 | Priority-queue enumeration with small memory; O(N log^2 N) bit time for the first N polynomially bounded outputs | This is a streaming/memory tradeoff, not the drift reduction or an O(n^2) total-time bound for our n-by-n output |
| Ferguson, Bailey and Arno, NAS-96-005 (1996), *Analysis of PSLQ, an Integer Relation Finding Algorithm*, Euclidean special case and historical discussion | Integer-relation discovery and real-number Euclid are classical | Section 6 uses ordinary capped Euclid, not a new integer-relation algorithm or a claim to invent commensurability detection |

Source links:

- Harper et al., Communications of the ACM 18(6), 347–349 (1975),
  [DOI](https://doi.org/10.1145/360825.360869),
  [author-uploaded text](https://www.researchgate.net/publication/234788834_Sorting_X_Y).
- Nick Fischer, SODA 2025,
  [primary preprint, version 1](https://arxiv.org/html/2410.21953v1),
  [proceedings DOI](https://doi.org/10.1137/1.9781611978322.155).
- Michael Eisermann, Mathematics of Computation 78 (2009), 591–613,
  [author's full paper](https://pnp.mathematik.uni-stuttgart.de/igt/eiserm/publications/bimonotone.pdf).
- Ferguson, Bailey and Arno,
  [NASA report](https://ntrs.nasa.gov/api/citations/19970009839/downloads/19970009839.pdf).
  The report version was inspected; this is not a claim to have checked the
  later journal version line by line.

Classical sorting boundaries:

- Michael L. Fredman, *How good is the information theory bound in sorting?*,
  Theoretical Computer Science 1(4), 355–361 (1976),
  [DOI](https://doi.org/10.1016/0304-3975(76)90078-5). Quadratic comparison
  bounds for general X+Y do not supply quadratic total time.
- Jean-Luc Lambert, *Sorting the sums (x_i+y_j) in O(n^2) comparisons*,
  Theoretical Computer Science 103(1), 137–141 (1992),
  [DOI](https://doi.org/10.1016/0304-3975(92)90089-X). Explicit comparison
  efficiency likewise must be distinguished from the bookkeeping cost.
- Kane, Lovett and Moran, *Near-optimal linear decision trees for k-SUM and
  related problems*, JACM 66(3) (2019),
  [DOI](https://doi.org/10.1145/3285953),
  [primary preprint, Section 1.1.2 and Theorem 1.2](https://people.csail.mit.edu/virgi/6.s078/papers/ksumldt.pdf).
  Sorting X+Y admits O(n log^2 n) linear queries, allowing comparisons of
  differences of sums. This is a query bound, not a uniform quadratic bound
  on all computation and output work; the queries are more general than
  comparisons of two original sum keys.
- [Open Problems Project, Problem 41](https://topp.openproblem.net/p41)
  records the general question and its classical references. It is a problem
  statement and bibliography, not evidence that this restricted theorem is new.
- Demaine, Ku and Solomon, MIT 6.006 (2020),
  [Recitation 5](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-spring-2020/cda4cc0c0e626bfbd30bc15fb78c3994_MIT6_006S20_r05.pdf),
  for stable counting/radix sorting and the polynomial-integer-range bound.

The Fredman and Lambert publisher abstracts and the TOPP bibliography were
checked; this review does not claim to have inspected Lambert's full proof.

Hardness terminology comes from reductions, not from an observed failure of
one sorter. Gajentaan and Overmars (1995),
[On a class of O(n^2) problems in computational geometry](https://people.csail.mit.edu/virgi/6.s078/papers/gajovermars.pdf),
introduce the 3SUM-hard framework. Barequet and Har-Peled (2001),
*Polygon Containment and Translational Min-Hausdorff-Distance between Segment
Sets are 3SUM-Hard*, further develop this context
([author's 1998 preprint inspected](https://sarielhp.org/p/98/nshard/nshard.pdf)).
These are decision-problem reductions, not a superquadratic lower bound for
the labelled full-output problem here. No reduction from general 3SUM or
general X+Y to this bounded-coordinate promise has been established here.

**Constructive additive combinatorics.** Randolph and Węgrzycki,
*Parameterized Algorithms on Integer Sets with Small Doubling: Integer
Programming, Subset Sum and k-SUM*, ESA 2024,
[primary paper](https://drops.dagstuhl.de/storage/00lipics/lipics-vol308-esa2024/LIPIcs.ESA.2024.96/LIPIcs.ESA.2024.96.pdf),
Section 2 and Theorem 5, explicitly find generalized progressions for
integer sets with bounded doubling. Their model uses integer words;
randomization and suppressed logarithmic factors enter the guarantee.
The conference paper defers the construction's proof to its full version;
we checked the statement and model, not that deferred proof. Stoian's
[STACS 2026 paper](https://doi.org/10.4230/LIPIcs.STACS.2026.79) applies this
machinery to convert structured weights into bounded integers.

Those results do not directly cover our class. For Y_j=j^2+sqrt(2)j,
equality of two pair sums forces both index sums and sums of squares to be
equal, hence the same unordered index pair. Thus
|Y+Y|=n(n+1)/2 and its doubling constant is (n+1)/2, not bounded.
Containment in a rank-two progression of polynomial volume is much weaker
than the small-doubling assumption. This distinguishes the hypotheses; it
does not prove novelty of our recognition algorithm.

**Verdict.** No inspected source establishes exactly the combination of
bounded integer coordinates, one linear real drift, arbitrary real X,
charged representation discovery and deterministic quadratic full output.
That makes the combined restricted theorem a candidate for further
prior-art checking, not an established novel result. Finite differences,
Euclid, pigeonhole approximation, arithmetic-progression sorting and radix
sorting are all classical; the broad idea of exploiting integer structure
in X+Y is at least as old as Harper et al. The discovery lemma is short
classical arithmetic and should not be presented as a major independent
contribution. Even if the precise combination is unrecorded, its usefulness
and publication significance would still require an application or a
substantially broader structural consequence.

The unordered detector adds an elementary rotation-orbit recognition
argument with multiplicities. Targeted searches on cyclic progression
recognition did not identify an exact prior match, but this is not evidence
of priority. The anchored candidate rule, sorted translation merge and
telescoping identity are basic tools. A referee should evaluate the full
restricted sorting consequence, not be asked to regard these ingredients
as independent discoveries.

## 10. Reproduction

```sh
python3 -m xy.sumset_quadratic_axis --verify
python3 -m xy.sumset_drift_discovery --verify
python3 -m xy.sumset_unordered_drift --verify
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

[Discovery implementation](../sumset_drift_discovery.py) and
[deterministic results](../results/sumset-drift-discovery.json): 1,089 promised
certificate checks, 123 exact full-sort checks, 29 independent finite
membership enumerations, two cutoff examples and three invalid-input checks.
Diagnostics through n=128 include undisclosed huge translations and tiny or
irrational scales, nonmonotone integer offsets, and rejected axes. The
independent membership oracle enumerates integer coordinates and solves
directly for the parameters, without Euclid; it also verifies an accepted
case outside the original bound. Sort checks use complete Cartesian sorting
and the independent rational-enclosure comparison oracle. These are finite
implementation checks; Section 6 supplies the completeness, termination and
cost proofs. No empirical speedup or floating-point robustness is claimed.

[Unordered implementation](../sumset_unordered_drift.py) and
[deterministic results](../results/sumset-unordered-drift.json): 3,418 rational
grid multisets checked against independently generated complete orbit sets;
1,452 shuffled promised inputs; 118 full sorts; 72 explicit permutation
checks; a disconnected-cycle trap; an acceptance outside the original
coordinate bound; five invalid inputs. Diagnostics run
through n=128. The grid oracle checks both acceptance and rejection, including
rational cycles and unequal multiplicities. Full sorts use complete Cartesian
sorting and the independent rational-enclosure order oracle. Section 7,
rather than the finite tests, proves the arbitrary-real theorem.
