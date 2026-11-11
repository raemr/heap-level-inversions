# A law of large numbers for minimum arbitrary-swap repair

**Update:** the former open sign condition and identity s=delta are now
proved in [transport-sign](transport-sign.md), with a rational certificate.
Statements below describing that identity as open record the earlier stage.
The new proof awaits independent review.

**Status:** newly derived research argument, with internal checks but no
independent review or established novelty. The finite-color optimization
machinery is existing colored-token-swapping theory. This note supplies a
heap-specific limit matrix and a passage from finitely many levels to the tree.
The numerical LP evaluations are exploratory, not certified intervals.
The subsequent [solver-free certificate](repair-certificate.md) now proves
0.174300579922 < s < 0.174300579981, including arithmetic and truncation errors.

Let n=2^{h+1}-1 and choose a distinct-label min-heap uniformly on the perfect
binary tree. Let S_h be its minimum arbitrary-swap distance to a level-ordered
heap, allowing intermediate arrangements to violate the heap condition.
Let M_h count elements whose current level differs from their target level.

## Result

There are deterministic constants mu and s such that

$$\frac{M_h}{n}\longrightarrow\mu,\qquad
\frac{S_h}{n}\longrightarrow s$$

in probability and in L1. In particular E[M_h]=mu*n+o(n) and
E[S_h]=s*n+o(n), with

$$0<\mu/2\le s\le\min(\mu,1/2).$$

Both constants have explicit representations below. A sequence s_K of
finite-dimensional linear programs satisfies

$$\boxed{s_K\uparrow s,\qquad 0\le s-s_K\le2^{-K-2}.}$$

This is a first-order law. It proves no CLT, convergence rate in h, or
finite-size correction for S_h.

## 1. The time/rank relation simplifies exactly

Use the repository's independent exponential-clock construction, with clock
rate equal to subtree size. Once j vertices have completed, the available
frontier subtrees partition the remaining n-j vertices. Their total rate is
therefore exactly n-j. The time until the next completion is Exp(n-j), and
the winning root is independent of that waiting time. Memorylessness then
applies at the next step.

Thus the ordered completion-time spacings are independent exponentials with
rates n,n-1,...,1. They are independent of the heap's rank labeling. Equivalently,
the multiset of all completion times has exactly the order-statistic law of n
independent Exp(1) observations. In particular its empirical CDF converges
uniformly in probability to

$$F(t)=1-e^{-t},\quad t\ge0.$$

This last convergence can be seen without a quantitative empirical-process
theorem: apply the bounded-variable law of large numbers at a finite CDF grid,
then use monotonicity and arbitrarily fine grids.

Write s for a vertex's **height above the leaves**, and define, with independent
terms along the path,

$$\lambda_j=2^{j+1}-1,\quad
T_{h,s}\overset d=\sum_{j=s}^h\operatorname{Exp}(\lambda_j),\quad
X_s=\sum_{j=s}^{\infty}\operatorname{Exp}(\lambda_j),\quad
F_s(t)=\Pr(X_s\le t),\quad p_s=2^{-s-1}.$$

Here X_s denotes a path time, while S_h denotes a swap count. The path
distribution F_s is the same one used in the mean/variance notes.

The finite-tree mixture identity is exact:

$$\sum_{s=0}^h\frac{2^{h-s}}{n}\Pr(T_{h,s}\le t)=1-e^{-t}.$$

Passing to the limit gives sum_s p_s F_s(t)=F(t). This yields explicit rank
quantiles, rather than an implicit mixture-CDF inversion.

## 2. Empirical convergence separately at each height

For fixed s, let H_(h,s)(t) be the fraction of height-s vertices completed by
time t. We show H_(h,s)(t)->F_s(t) in L1.

Fix K>=s. Remove clocks above height K from every path. The resulting height-s
indicators lie in 2^{h-K} independent, identically distributed height-K blocks.
The block averages are in [0,1], and their mean has distributional expectation
F_s^(K)(t), the CDF of the path truncated at K. Its variance is at most
1/(4*2^{h-K}), so its L1 deviation from F_s^(K)(t) vanishes as h grows.

The deleted upper-path time U is independent of a vertex's retained path, and

$$\mathbb E U\le\sum_{j>K}\lambda_j^{-1}\le2^{-K}.$$

The retained path has density bounded by lambda_s, because it contains an
independent Exp(lambda_s) summand. Therefore changing its indicator by adding
U has expected cost at most lambda_s*2^{-K}. The same bound compares the
finite-path CDF F_s^(K) to F_s. Consequently

$$\limsup_{h\to\infty}\mathbb E|H_{h,s}(t)-F_s(t)|
\le2\lambda_s2^{-K}.$$

Let K grow. Monotonicity and a finite grid upgrade pointwise convergence to
uniform-in-t convergence in probability, since F_s is continuous.

Each F_s is strictly increasing on (0,infinity). Indeed, writing
X_s=Exp(lambda_s)+R, the independent tail R has positive probability to be
less than every epsilon>0: choose a sufficiently far tail of small expectation
and constrain the finitely many preceding summands. The convolution density
lambda_s*E[exp(-lambda_s*(t-R))*1_(R<t)] is positive for every t>0.

## 3. The limiting level-transport matrix

Index both current and target levels by height above the leaves. Target height
t consists of ranks 2^{h-t},...,2^{h-t+1}-1. Its limiting rank fraction interval
is (2^{-t-1},2^{-t}]. Set

$$q_0=\infty,\qquad q_t=-\log(1-2^{-t})\quad(t\ge1).$$

Let A^(h)_(s,t) count elements currently at height s whose ranks put their target
at height t. Then, for every fixed s,t,

$$\boxed{\frac{A^{(h)}_{s,t}}n\longrightarrow
a_{s,t}:=p_s\bigl(F_s(q_t)-F_s(q_{t+1})\bigr).}$$

To justify the random rank thresholds, the global empirical-CDF convergence
in section 1 makes each fixed interior order statistic converge to q_t.
Sandwich the height-s empirical CDF at that random threshold between its
values at q_t-epsilon and q_t+epsilon, use section 2, then let epsilon decrease.
For t=0 the upper threshold includes all ranks, so no infinite-quantile argument
is needed. The endpoint rounding contributes o(1).

The limiting matrix has row and column sums p_s and p_t. The column identity
also follows directly from sum_s p_s F_s=F. All its entries are positive.

Hence

$$\boxed{\mu=1-\sum_{s\ge0}a_{s,s}.}$$

The omitted diagonal tail after s=K is at most sum_(s>K) p_s=2^{-K-1}.
This proves M_h/n->mu by truncating the sum, since the finite-tree upper-level
mass has the same limiting bound. Boundedness upgrades convergence in
probability to L1. Positivity follows, for example, from a_(0,1)>0.

## 4. Finite-color fractional cycle optimization

For a nonnegative balanced q-by-q matrix B, discard diagonal entries and
consider all directed simple cycles C on the q colors. Define

$$L(B)=\min_{x_C\ge0}\sum_C(|C|-1)x_C,
\qquad \sum_{C\ni(i,j)}x_C=B_{ij}\quad(i\ne j).$$

Balanced means each row sum equals its corresponding column sum. Every
balanced directed flow decomposes into cycles, so the LP is feasible.
It is positively homogeneous and subadditive. Also 0<=L(B)<=sum_(i!=j)B_ij.

For an integer matrix B the same program with integer x_C is exactly the
minimum arbitrary-swap count S(B), by the established cycle decomposition
characterization in [arbitrary-swap repair](arbitrary-swap-repair.md).

**Uniform integrality gap at fixed q.** Let x be an optimum fractional solution
and take floor(x_C) copies of each cycle. The remaining matrix is balanced,
nonnegative and integer, with at most

$$D_q=\sum_{C}|C|$$

remaining edge mass. Decompose it into cycles and repair each. The total cost
of this completion is at most D_q. Since the fractional optimum is a lower
bound, we have

$$0\le S(B)-L(B)\le D_q.$$

D_q depends only on q, not on the number of elements. This is a convergence
argument, not an efficient algorithm claim as q grows.

**Continuity where needed.** Suppose A has strictly positive off-diagonal
entries, and B is balanced and tends to A. For epsilon tending to zero,
(1-epsilon)A<=B<=(1+epsilon)A entrywise off the diagonal. The differences are
balanced nonnegative matrices. Subadditivity and the bound by total edge mass
then imply L(B)->L(A). Thus no unexplained continuity assumption about the
integer optimization is needed.

## 5. Collapse the upper levels, then remove the collapse

Keep heights 0,...,K as separate colors and collapse all heights >K into one
color *. Let B^(K) be the corresponding aggregation of a, including its
diagonal. It is a (K+2)-by-(K+2) balanced matrix with positive entries and
marginals p_0,...,p_K,p_*, where p_*=2^{-K-1}. Define

$$s_K=L(B^{(K)}).$$

For the finite heap, define the analogous integer matrix B^(h,K) and let
S_(h,K) be the optimum for this collapsed target. Section 3 and row/column
identities give B^(h,K)/n->B^(K) entrywise in probability. Section 4 gives

$$\frac{S_{h,K}}n- L\left(\frac{B^{(h,K)}}n\right)\longrightarrow0,
\qquad \frac{S_{h,K}}n\longrightarrow s_K.$$

These variables are bounded, so the convergence holds in L1 as well.

Coarsening target colors relaxes the problem, hence S_(h,K)<=S_h. Once a
collapsed optimum is executed, every element outside the upper bucket is at
its correct level. The upper bucket has m=2^{h-K}-1 positions, of which
2^{h-K-1} belong to its largest level. Fix every position outside that largest
level in at most one swap each, always selecting a token of the needed color
from a position not already fixed. The remaining largest-level positions are
then automatically correct. Thus, for h>=K+1,

$$0\le S_h-S_{h,K}\le2^{h-K-1}-1.$$

Refining the bucket also gives S_(h,K)<=S_(h,K+1). Taking limits shows that s_K
is increasing, bounded, and that for J>K,

$$0\le s_J-s_K\le2^{-K-2}.$$

Its limit s exists, with the advertised error bound. Finally

$$\limsup_h\mathbb E\left|\frac{S_h}{n}-s\right|
\le2^{-K-2}+|s_K-s|\le2^{-K-1},$$

so letting K grow proves the L1 law. The elementary bounds M_h/2<=S_h<=M_h
give mu/2<=s<=mu. Fixing every nonleaf position also gives S_h<=2^h-1 and
therefore s<=1/2.

## 6. Numerical exploration and its limits

`repair_limit.py` evaluates the finite exponential-path CDF through cutoff L:

$$F_s^{(L)}(q_t)=1-\sum_{j=s}^{L}
\left[\prod_{\substack{k=s\\k\ne j}}^L
\frac{\lambda_k}{\lambda_k-\lambda_j}\right](1-2^{-t})^{\lambda_j},\quad t\ge1.$$

The analytic path error is at most lambda_s*2^{-L}. This follows from the
same independent-tail/density bound as in section 2. The calculations use
80-digit Decimal arithmetic, L=50, then a binary64 SciPy/HiGHS LP. Finite
mixture identities and small integer-optimum examples are checked separately.
The run is recorded in `results/repair-limit-exploratory.json`.

Representative rounded values are:

| K | Numerical s_K | Rigorous bound on s-s_K for exact s_K |
|---|---|---|
| 0 | 0.0818460 | 0.25 |
| 2 | 0.1509460 | 0.0625 |
| 4 | 0.1684557 | 0.015625 |
| 6 | 0.1728390 | 0.00390625 |

The truncated misplaced fraction is approximately 0.3420183, with omitted
diagonal mass at most 2^-21 before accounting for path and arithmetic errors.
These figures suggest the scale of the constants but are **not numerical
certificates**. In particular, adding the analytic bound to a floating-point
LP output does not produce a certified interval without controlling the LP,
path and arithmetic errors. No precise value of s is asserted here.

Reproduce using NumPy and SciPy (optional dependencies for this exploratory
script; the exact finite repair and maximum scripts use the standard library):

```sh
python3 -m repair.repair_limit --verify > repair/results/repair-limit-exploratory.json
```

## 7. Priority and remaining work

The colored-token cycle formulation, classical exponential-race facts, laws
of large numbers, and fixed-dimensional LP relaxation are existing tools.
The candidate project-specific contribution is their combination with the
heap clock paths to yield the explicit infinite level-transport matrix and
an effective approximation to the arbitrary-swap limit. A bounded literature
search has not established priority for this statement.

Next work: independent review of the matrix and truncation argument and the
new certificate; finite-size corrections; fluctuations; and whether
requiring every intermediate arrangement to remain a heap changes the limit.
The latter constrained distance is not analyzed here.

Primary background: Yamanaka et al., [Swapping Colored Tokens on Graphs](https://arxiv.org/html/1803.06816v1),
section 4.4. The heap-clock sampler and its uniformity proof are in
[limiting mean](../../inversions/notes/limiting-mean.md). LP API documentation:
[SciPy linprog](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.linprog.html).
