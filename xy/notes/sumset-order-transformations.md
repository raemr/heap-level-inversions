# Joint transformations of the sum order

Status: proved worst-case generator requirement Theta_p(n/log(n+1)) for
joint sum-order realizations with integer coordinates in [0,n^p], for each
fixed positive integer p. In
particular, fixed or polylogarithmic generator counts do not suffice.
Exponential-range integer realizations always exist and sometimes require
linearly many bits.
No quadratic general-input transformer is obtained. A sparse-comparison-DAG
route is specified. Immediate-local edges, fully sorted small Cartesian
tiles, and even those tiles augmented by coarse global buckets fail its
linear-entropy target in the precise senses below.

## 1. What the transformation must do

Given sorted length-n real axes X,Y, seek replacements U,V with the same
pair identities such that

\[
\operatorname{sgn}(x_i+y_j-x_k-y_l)
=\operatorname{sgn}(u_i+v_j-u_k-v_l).
\tag{1}
\]

The replacements may depend jointly on both inputs. Their original numeric
values, scales and additive relations need not be preserved beyond (1).
The intended application was to put one replacement axis in the class
handled by the [bounded rank-two sorter](sumset-lattice-drift.md#8-joint-recovery-through-bounded-integer-relations).
Theorem 1 below rules out this universal bridge, regardless of construction
time. It does not rule out coarse keys followed by charged repair,
pair-dependent representations, growing rank, or decomposition into pieces.

## 2. Strict sum comparisons can force distinct subset sums

For n>=2 define

\[
x_0=y_0=0,\qquad x_i=3^{i-1},\quad y_i=\sqrt2\,3^{i-1}
\quad(1\le i<n).
\tag{2}
\]

All n^2 sums are distinct: equality separates their rational and sqrt(2)
coefficients and hence forces both indices to agree. For 1<=i<n-1,

\[
x_{i+1}+y_0>x_i+y_i,\qquad x_0+y_{i+1}>x_i+y_i,
\tag{3}
\]

since 3>1+sqrt(2) and 3 sqrt(2)>1+sqrt(2).
For any replacements preserving these comparisons, translate each axis so
u_0=v_0=0. Both axes remain increasing. Put s_i=u_i+v_i. Then

\[
u_{i+1}>s_i,\quad v_{i+1}>s_i,\qquad
v_i>\sum_{t=1}^{i-1}v_t,\quad
u_i>\sum_{t=1}^{i-1}u_t\quad(1\le i<n).
\tag{4}
\]

Indeed u_i>=sum_{t<i}v_t by telescoping the first recurrence, and the
second then gives the bound on v_i; the U argument is symmetric. Thus each
positive offset sequence is superincreasing. Its 2^(n-1) subset sums are
distinct: the largest index where two subsets differ dominates all smaller
terms. This property is forced by the sum order, not by retaining magnitudes.

### Theorem 1: no universal bounded-rank compression

Suppose a replacement of (2) has

\[
v_i=\tau+\sum_{t=1}^r g_t A_{it},\qquad
A_{it}\in\{0,\ldots,M\},\qquad n\ge2.
\]

Here rank means the number of generators under this coordinate bound;
rational independence of the generators is not required. Put L=n-1 and
z_i=A_i-A_0, so z_i lies in [-M,M]^r and v_i-v_0=g dot z_i. Distinct
numeric subset sums require distinct integer coordinate sums. All such
coordinate sums lie in [-LM,LM]^r, so counting gives

\[
\boxed{\quad 2^{n-1}\le \bigl(2(n-1)M+1\bigr)^r.\quad}
\tag{5}
\]

This allows arbitrary real generators with any signs, magnitudes or
near-cancellation. For every fixed r it requires M=2^{Omega_r(n)}.
Therefore, for fixed r,p,
there is no universal joint transformation satisfying (1) that puts either
replacement axis in an r-generator integer box of side n^p. This covers
rank two even when the other replacement axis is completely unrestricted.
It also covers the relaxed polynomial bounds returned by our detector.

For r=2, (5) forces M>=(2^((n-1)/2)-1)/(2(n-1)). At n=65 the integral
bound is M>=2^25; at n=129 it is M>=2^56. These are lower bounds, not sharp
finite thresholds. When M=n^p, (5) instead reads

\[
r\ge\frac{n-1}{\log_2(2(n-1)n^p+1)}
=\Omega_p\!\left(\frac n{\log(n+1)}\right).
\]

In particular, increasing the generator count only polylogarithmically
does not provide a universal polynomial-coordinate representation.

**Fixed lexicographic tie-breaking does not evade the example.** If only
the decorated order (u_i+v_j,i,j) must match the original strict sum order,
the first inequality in (4) may weaken to >=, while the second stays strict:
(0,i+1) has lexicographically smaller labels than (i,i). Axis offsets remain
nonnegative. Moreover (0,1) must follow (1,0), forcing v_1>u_1>=0. Thus
telescoping still gives v_i>sum_{t<i}v_t; (5) still applies to V. Also
u_2>=s_1>0, and the U offsets from index 2 are superincreasing, since the
strict V recurrence and v_1>0 give u_{i+1}>sum_{t=2}^i u_t. Their subset
count gives (5) with n-2 instead of n-1. Thus the same asymptotic obstruction
holds for U. This extension uses those specified labels, not an arbitrary
pair-dependent repair or re-labelling scheme.

**This is not a sorting lower bound.** The witness itself sorts in O(n^2):
group pairs by k=max(i,j). The minimum in shell k is x_k, which exceeds
the maximum x_{k-1}+y_{k-1} in all earlier shells. Within shell k, merge
the two sorted lists (k,j), 0<=j<=k, and (i,k), 0<=i<k. Their lengths sum
to 2k+1, and all shells together contain n^2 outputs. The point is that
global coordinate compression is unnecessary for an easy order.

## 3. A universal integer realization exists, but its range is exponential

**Proposition 2 (elementary polyhedral bound).** Every weak sum order of
two length-n real axes has an integer realization with both axes in
[0,5^{n-1}], retaining equality classes and pair identities.

For n=1 take both replacements zero. Otherwise translate x_0=y_0=0 and
use d=2n-2 remaining variables z. Require z>=0. In the known sorted list of
all labelled sums, constrain each consecutive strict increase to be >=1
and each consecutive equality to be zero. The resulting finite system is
feasible: scale the original coordinates by the reciprocal of their least
positive consecutive sum gap. If there are no strict increases, zero works.

This polyhedron is contained in the nonnegative orthant and has a vertex.
For completeness, minimize the sum of its coordinates: a nonempty bounded
sublevel set is compact; an extreme point of the optimal face is a vertex
of the original polyhedron. At a vertex select d independent active rows
of its constraint matrix C. Each has entries 0,+1,-1 and squared norm at
most 4; nonnegativity rows have norm 1. The right side b has entries 0 or 1.

Let D=|det C|>=1. Cramer's rule shows Dz is integral. In a numerator matrix
obtained by replacing one column of C by b, each row has squared norm at
most 5. Hadamard's bound therefore gives

\[
0\le (Dz)_i\le 5^{d/2}=5^{n-1}.
\tag{6}
\]

Multiplying by D preserves every strict inequality and equality, proving
the proposition. Thus O(n) bits per coordinate suffice. Conversely a
positive superincreasing integer sequence of length n-1 ends at an integer
at least 2^{n-2}. Thus Omega(n) bits are sometimes needed even for just one
integral replacement axis with the other unrestricted.
The exponential-versus-polynomial distinction is inherent in this route.

**Matching generator-count scale.** Fix a positive integer p and M=n^p.
Expand each integer from (6) in base M+1. Its digits lie in [0,M], and at most

\[
r\le\left\lceil\log_{M+1}(5^{n-1}+1)\right\rceil
=O_p\!\left(\frac n{\log(n+1)}\right)
\]

generators 1,M+1,(M+1)^2,... suffice for both replacement axes. Combined
with (5), the worst-case generator requirement for universal joint
order-preserving representations is Theta_p(n/log(n+1)). This is an
existence statement. It neither constructs the unknown sum order quickly
nor extends our fixed-rank sorter to this growing generator count. The
total input-coordinate table would fit within quadratic size; processing
all coordinates separately for every output would not fit quadratic time.

**The algorithmic costs are unresolved.** This proof assumes the sum order
is already known. One can instead list all comparisons, but there are
Theta(n^4) of them. Neither construction supplies a quadratic preprocessor.
Even if an O(n)-bit realization were given for free, ordinary base-n radix
sorting would use O(n/log(n+1)) digit passes, yielding an O(n^3/log(n+1))
upper bound by that method, not the desired O(n^2). This is not a lower
bound on every algorithm for those integer keys.

The toy vertex enumerator deliberately starts with full comparison sorting
and is limited to n<=3. It verifies (6); it is not the missing transformer.

## 4. A different representation: a sparse comparison DAG

An order representation need not be another sumset. Let N=n^2 and construct
a directed acyclic graph G whose vertices are the labelled sums and whose
edges are valid comparisons. Van der Hoog, Rotenberg and Rutschmann,
*Simpler Optimal Sorting from a Directed Acyclic Graph*, Theorem 1, give
completion in O(N+|E(G)|+log e(G)) time with a constant-time comparison
oracle, where e(G) is the number of linear extensions. Thus a construction
costing O(N), with O(N) edges and log e(G)=O(N), would suffice. All three
conditions matter; a known sorted chain is not free preprocessing.
[Primary paper, Algorithm 1 and Theorem 1](https://arxiv.org/html/2407.21591v6).

### Immediate-local comparisons do not supply that certificate

Test the grid edges plus a comparison of the two opposite corners
(i+1,j),(i,j+1) in each unit cell. This has
2n(n-1)+(n-1)^2=O(N) edges and is constructible in O(N).
On X_i=i, Y_j=sqrt(2)j, every new edge goes from (i+1,j) to (i,j+1).
The integer potential i+2j increases strictly on all edges. Let L_t count
the vertices with potential t. Arbitrarily permuting each potential level
and concatenating levels gives at least

\[
e(G)\ge\prod_t L_t!\ge (\lfloor n/2\rfloor!)^n,
\qquad \log e(G)=\Theta(n^2\log(n+1)).
\tag{7}
\]

The second inequality uses the n levels n-1<=t<=2n-2, each containing at
least floor(n/2) vertices. This closes only the proposed local-DAG entropy
certificate. Most of these linear extensions need not be realizable sum
orders, so (7) is not an X+Y comparison lower bound or a lower bound on the
completion algorithm's cost for this particular numerical input.

More generally, if a DAG on N vertices has height H, its longest-path layers
give log e(G)>=N log(N/H)-O(N), using the product of layer factorials.
Hence log e(G)=O(N) requires H=Omega(N): this approach must cheaply discover
a chain containing a constant fraction of the output, rather than merely
adding many local comparisons. This is a necessary condition for the
entropy certificate, not for all possible quadratic sumset algorithms.

### Fully sorted local blocks still fail the entropy target

Give each axis a partition into consecutive intervals, of maximum lengths
a and b respectively. Consider exactly this certificate G: the ordinary
row/column grid edges, together with a chain through the complete sorted
order of each Cartesian tile. All local sorting is granted for free in
the following argument. Transitive closure adds no extra information.
An arbitrary input-dependent choice of these axis partitions is allowed.

**Proposition 3.** The height of G is at most n(a+b). Thus if both a and b
are o(n), its extension count satisfies log e(G)=omega(n^2).

A path can change tile only through a grid edge. Tile row and column
indices therefore never decrease. The number of visited vertices is at
most the sum of tile areas along a monotone tile path. Charge a tile entered
vertically to b times its row-block length, and one entered horizontally to
a times its column-block length. Charge the starting tile to its row.
Every row or column is charged at most once, giving n(a+b). Apply the
height inequality above with N=n^2. This proof concerns product partitions;
it does not cover arbitrary overlapping or nonrectangular pieces.

For a uniform b-by-b tiling with n=mb, the path bound is sharper:
H<=(2m-1)b^2. There is also an explicit extension-count lower bound,
independent of all numerical values and of the internal tile permutations.
Group tiles by the sum of their two tile indices. If k_d is the number of
tiles in coarse diagonal d, arbitrarily interleave their k_d chains, each
of length b^2, and concatenate the coarse diagonals. Every grid edge between
tiles goes to the next coarse diagonal, so all these extensions are valid:

\[
e(G)\ge\prod_{d=0}^{2m-2}
\frac{(k_d b^2)!}{(b^2!)^{k_d}},\qquad
k_d=\min(d+1,2m-1-d).
\tag{8}
\]

With natural logarithms, log(t!)>=t log t-t and log(t!)<=t log t imply
log e(G)>=N log(m/2)-N: use sum k_d=m^2 and convexity to bound
sum k_d log k_d>=m^2 log(m/2). Conversely any extension interleaves the
m^2 fixed tile chains, so log e(G)<=2N log m. Consequently

\[
\log e(G)=\Theta(N\log(n/b))\quad\text{when }n/b\longrightarrow\infty.
\tag{9}
\]

This holds for every input under the specified certificate, not just a
bad numerical family. Polylogarithmic block lengths leave Theta(N log n)
entropy. A completion theorem whose bound depends on log e(G) therefore
does not become quadratic merely because all local orders became cheap.
This is not a lower bound on completing the actual numerical input using
additional additive information or specially chosen comparisons.

### Even coarse global separation need not finish the merge

The next test gives the certificate substantial extra information. Take
X_i=n i, Y_j=(n+1)j. The distinct sums are n(i+j)+j and hence sort first
by d=i+j, then by j. Grant the correct ordering of all 2n-1 antidiagonal
buckets, each of size at most n, in addition to full orders of all tiles.
These buckets themselves can be sorted by their displayed formula; that
formula's within-bucket order is deliberately not part of the certificate.

Let L_d be a bucket's size and l_{d,p,q} its intersection size with tile
(p,q). Within a bucket no two distinct grid positions are coordinate-wise
comparable. Different tiles have no within-bucket comparison edge, and a
path through another bucket cannot return. The induced order is therefore
exactly a disjoint union of chains, giving the **exact** extension count

\[
e(G^+)=\prod_{d=0}^{2n-2}
\frac{L_d!}{\prod_{p,q}l_{d,p,q}!}.
\tag{10}
\]

For equal block length b, each l<=b. The same factorial inequalities and
sum L_d=N give log e(G^+)>=N log(n/(2b))-N. A diagonal meets at most
2m-1 tiles, so assigning a tile label to every position gives the upper
bound log e(G^+)<=N log(2m). Thus (9) holds for this stronger certificate
as well when m=n/b tends to infinity. Coarse buckets plus local orders
still do not provide the desired linear-entropy representation.

The complete separation relations need not require a dense graph: add a
start and end boundary vertex per bucket, with edges start->each entry->end
and end->next start. This uses O(N) edges and O(n) auxiliary vertices and
preserves exactly the same extension count. The verifier compares that
compact graph against the explicit dense graph and formula (10).

At n=4 the exact counts on this witness are:

| Block length b | Local orders plus grid | Also grant all bucket separation |
|---|---:|---:|
| 1 | 24,024 | 3,456 |
| 2 | 1,760 | 216 |
| 4 | 1 | 1 |

The many extensions of G and G^+ are abstract orders; most need not be
realizable by X+Y. The witness has the simple quadratic order (d,j), so
these counts are not a numerical sorting lower bound, a runtime lower
bound for a particular completion algorithm, or evidence against a
different decomposition with extra comparisons between pieces.

### Cheap local sorting is already known; the missing work is global

Grønlund and Pettie, *Threesomes, Degenerates, and Love Triangles*, Section
5.1, use candidate permutations and bichromatic dominance reporting to
determine orders of all small Cartesian boxes. For a suitable
b=Theta(sqrt(log n/log log n)), the compact orders are obtained in
subquadratic time; explicitly emitting every box costs O(N). The primary
argument was inspected, not reimplemented here.
[Primary paper, Section 5.1](https://arxiv.org/pdf/1404.0799).
Gold and Sharir, *Improved Bounds for 3SUM, K-SUM, and Linear Degeneracy*,
Section 3.2, give a separate account and generalize the surrounding search
algorithm. [Primary paper](https://www.cs.tau.ac.il/~michas/3SUM-Full-Version.pdf).

Those methods address local orders and decision/search tasks, not full
global X+Y sorting. Equations (8)-(10) explain why discarding their other
additive information and retaining only local chains is insufficient for
the low-entropy DAG route. Repeating the local-sorting achievement would
not resolve our remaining problem. A candidate merge must specify which
additional relations between pieces it uses and charge their discovery.

## 5. Sources, significance and next obligation

The order-cone formulation is classical. Harper, Payne, Savage and Straus,
*Sorting X+Y* (1975), Theorem 3, already describe the cones cut out by sum
comparisons. [Author-uploaded text](https://www.researchgate.net/publication/234788834_Sorting_X_Y).
The determinant bounds above are elementary, not a claimed new general
integer-realization theory.

Frank and Tardos's 1987
[weight-reduction paper](https://doi.org/10.1007/BF02579200) is the related
algorithmic precedent for replacing weights while retaining order information.
Its publisher abstract was inspected; the original full proof was not
available in this check. Dadush, Eisenbrand and Rothvoss's
[Theorem 8](https://link.springer.com/article/10.1007/s10107-024-02084-1)
states the rational-input sign-preserving result with exponential magnitude
bounds. It supplies neither a quadratic bound nor an arbitrary-real
same-model implementation for the task here. It is not used in our proof.

The DAG paper's Algorithm 1 and Theorem 1 were read in the primary text;
its referenced finger-tree and order-maintenance implementations were not
reimplemented or independently audited here. No exact prior-art claim is
made for (5). Its counting step is classical: sets with all subset sums
distinct are called dissociated, and the proof of Theorem 2 in Lev and
Yuster, *On the Size of Dissociated Bases* (2011), uses the same injection
into bounded integer coefficient vectors.
[Primary text, proof of Theorem 2](https://math.haifa.ac.il/seva/Papers/DisBases.pdf).
The specific application here is that a strict sum order forces
superincreasing offsets in every joint realization. Priority for that
application or the matching generator-count statement has not been established.

The concrete decision is to stop searching for a universal joint transform
into fixed bounded rank: (5) rules it out. A useful next proposal must allow
multiple local representations with paid recombination, growing rank with
a new cost analysis, or a nonnumeric order certificate. The sparse-DAG target
is precise, but local sorting and coarse separation alone leave the entropy
in (9). The block-count arguments are elementary partial-order bounds, not
claimed new results in sorting theory. A cheap construction using relations
between different pieces remains open here. No unrestricted speedup has
been found.

The [shared-gap investigation](sumset-structured-repair.md#6-an-exact-global-transformation-into-a-colored-sequence)
now supplies an O(n^2)-symbol representation retaining every global rank.
Its construction and decoding still exceed the target budget; generic
colored-sequence decoding admits a binary-matrix-product reduction that
does not apply automatically to realizable gap words.

## 6. Verification

`python3 -m xy.sumset_order_transforms --verify` checks subset-sum injection
in bounded-coordinate boxes, the superincreasing witness and its shell
sorter through n=128, 71 exact small integer realizations and their digit
expansions (including ties and extreme scales), generator-count bounds,
and local-DAG certificates.
The result file is [sumset-order-transforms.json](../results/sumset-order-transforms.json).
`python3 -m xy.sumset_block_certificates --verify` checks 16,153 local
graphs over all small contiguous product partitions, plus nonuniform and
extreme-scale cases. It compares (10) to exact subset-DP extension counts
of both the dense and compact graphs, and checks the tile-path bound and
(8). [Exact results](../results/sumset-block-certificates.json).
Its local sorting and dense graph are verification machinery, not a claimed
fast preprocessor. Finite checks verify implementations; (4)–(10) establish
the general statements.
