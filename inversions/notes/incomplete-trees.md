# Complete binary trees with a partial last level

Status: leading mean term proved on all complete binary shapes (author proof,
unreviewed); second-order mean term, variance limit and CLT are conjectures
with exact finite data and Monte Carlo evidence.

## Question and baseline

Model: n distinct labels, uniform valid min-heap labeling of the complete
binary tree on n nodes (array heap shape, children 2i+1, 2i+2), equivalently
the output of Floyd's bottom-up construction on a uniform permutation
([uniformity](heapify-uniformity.md) covers every shape). Statistic:

$$I(n)=\#\{(u,v):\operatorname{depth}(u)<\operatorname{depth}(v),\ A(u)>A(v)\}.$$

Baseline: for perfect trees E I=cn^2-beta n+kappa log2 n+O(1), Var/n^3->v
and a CLT ([parameter status](parameter-status.md), [block limit](variance-limit.md)).
Question: how do the mean, variance and CLT behave for arbitrary n?

Notation: H=floor(log2 n), m=n-2^H+1 nodes on level H, and the fill fraction
alpha=m/2^H in (0,1], so n+1=2^H(1+alpha). With x=log2(n+1)-H in (0,1],
alpha=2^x-1; any function of alpha is a 1-periodic function of log2(n+1).
alpha=1 is the perfect tree; alpha->0 approaches the perfect tree of height H-1.

## Level convention

Level means depth from the root, as in the paper. Reasons: (1) it is the
array row floor(log2(i+1)) that heap implementations use, so I(n) is still the
breadth-first reading inversion count minus within-row inversions, and its
zero set is still the level-ordered heaps; (2) height above the leaves does
not partition an incomplete heap into rows (a childless node on level H-1 has
height 0, like the nodes below it); (3) the perfect-tree results are the
special case alpha=1 of the same definition. Section 3 shows that the
alternative height convention has the constant leading term c, so all
periodic behaviour below comes from the depth convention.

## 1. Theorem (leading mean term)

Let lambda_k=2^{k+1}-1, S_r=sum_{k>=r}Exp(lambda_k) with independent copies
S', p_rs=Pr(S'_s<S_r) (so p_rr=1/2), and c=sum_{r>s>=0}2^{-r-s-2}p_rs. Define

$$D=\sum_{r\ge1}2^{1-2r}p_{r,r-1},\qquad A=\tfrac13-\tfrac D2,\qquad
F(\alpha)=c+A\,\frac{\alpha(1-\alpha)}{(1+\alpha)^2}.$$

**Theorem.** There is an absolute C with
|E I(n)-F(alpha_n)n^2| <= C n (log2 n)^2 for all n>=2. Hence
E I(n)/n^2-F(alpha_n)->0, and E I(n)/n^2 has no limit.

Numerics (binary64, truncation R=30, K=60, rounding not certified):
c=0.0275450710, D=0.1008782307, A=0.2828942180. F is continuous on [0,1],
F(0)=F(1)=c, A>0 since p_{r,r-1}<1 gives D<2/3, and F is maximal at
alpha=1/3 (x=log2(4/3)=0.415) with F(1/3)=c+A/8=0.0629068483, about 2.28c.
So the leading coefficient oscillates between c and 2.28c in every dyadic
range; the oscillation is not small.

Interpretation: vertex u is *full* if its subtree is perfect with bottom on
level H, *short* if perfect with bottom on level H-1; its local height r(u)
is that subtree's height. Two kinds of pairs differ from the perfect tree.
A short u and full v of equal local height lie on different depths and the
deeper one rings first with probability 1/2 (gain 2/3 in the weighted sum).
A full u of height s+1 and short v of height s share a depth and are not
counted (loss D).

### Proof

*Classes.* Every vertex outside the spine (ancestors of node n-1 together
with all vertices whose subtree is not perfect; at most H+1 vertices, one per
depth) is full or short. Full vertices of local height r are the floor(m/2^r)
depth-(H-r) vertices whose subtrees contain 2^r level-H nodes; short ones are
the 2^{H-1-r}-ceil(m/2^{r+1}) depth-(H-1-r) vertices with no level-H
descendant. With N=2^H these counts are alpha N2^{-r}+O(1) and
(1-alpha)N2^{-r-1}+O(1). A full vertex of height r has depth H-r; a short
one H-1-r. Consequently depth(u)<depth(v) implies r(u)>=r(v), and between
classes: full-full and short-short iff r(u)>r(v); full u, short v iff
r(u)>=r(v)+2; short u, full v iff r(u)>=r(v).

*Clocks.* Use the exponential-clock construction of the
[mean note](limiting-mean.md): vertex x gets Exp(t_x), t_x its subtree
size, and labels follow ringing order. For incomparable u,v with LCA w,
let A_u be the sum of the clocks strictly below w on the path to u
(inclusive of u). Then E I(n)=sum Pr(A_v<A_u) over incomparable pairs with
depth(u)<depth(v); ancestor pairs never invert.

*Main term.* Put M(n)=sum over non-spine pairs with depth(u)<depth(v) of
p_{r(u),r(v)}. Spine pairs and comparable pairs number O(nH). Replacing class
sizes by alpha N2^{-r} and (1-alpha)N2^{-r-1} costs at most O(H) classes times
O(1) error times O(n), and the classes r>H that the ideal weights add carry
O(n) total mass. Summing the four class cases:

$$\frac{M(n)}{N^2}=4c\alpha^2+c(1-\alpha)^2+\frac{\alpha(1-\alpha)}2
\Bigl[(4c-D)+(4c+\tfrac23)\Bigr]+O(H/N),$$

using sum_{r>s}2^{-r-s}p_rs=4c, sum_r 4^{-r}/2=2/3 and
sum_{r=s+1}2^{-r-s}p_rs=D. Divide by (1+alpha)^2=(n+1)^2/N^2: the bracketed
polynomial over (1+alpha)^2 simplifies to F(alpha) (the alpha(1-alpha)
coefficient is 8c-D/2+1/3 and 4c a^2+c(1-a)^2+4c a(1-a)=c(1+a)^2). Thus
M(n)=F(alpha_n)n^2+O(nH).

*Coupling error.* Fix a non-spine pair, r=r(u)>=s=r(v). Let ell_u be the
distance from u to w and J_u the distance from u to its nearest non-perfect
ancestor (infinite if none). The first min(ell_u,J_u) clocks on u's path have
rates lambda_r, lambda_{r+1}, ...; couple them with the first terms of S_r. A
non-perfect ancestor at distance j has subtree height at least r+j, so rate
at least 2^{r+j}, and lambda_{r+j}>=2^{r+j}. Hence

$$\mathbb E|A_u-S_r|\le 2^{1-r}\bigl(2^{-\ell_u}+2^{1-J_u}\bigr),$$

and likewise for v. Condition on everything except v's own clock
Exp(lambda_s), shared by A_v and S'_s; its distribution function is
lambda_s-Lipschitz. Hence, using lambda_s<2^{s+1},

$$|\Pr(A_v<A_u)-p_{rs}|\le 4\cdot2^{s-r}(2^{-\ell_u}+2^{1-J_u})
+4(2^{-\ell_v}+2^{1-J_v}).$$

Sum over pairs. In a complete tree a vertex ell levels above u has height at
most r+ell+1, and a subtree of height h has at most 2^{h-s+1} vertices of
local height s. (a) For fixed u, ell: sum over s<=r of 2^{r+ell-s+2}2^{s-r-ell}
is 4(r+1); over ell<=H and u this is O(nH) because sum_u r(u)=O(n).
(b) For fixed v, ell: u of height r>=s in a subtree of height <=s+ell+1 number
at most 2^{ell+3}; times 2^{-ell} over ell<=H and v gives O(nH).
(c) For fixed u: sum_{s<=r}2^{H-s+1}2^{s-r}=(r+1)2^{H-r+1}. A vertex at
distance J below the spine vertex z (depth d_z) has 2^{H-r}<=2^{d_z+J+1},
there are 2^{J-1} of them, and r<=H-d_z-J; summing J gives O(2^H) per z and
O(nH) overall. (d) For fixed v the factor is O(n), and
sum_v 2^{-J_v}<=sum_z sum_J 2^{J-1}2^{-J}=O(H^2), giving O(nH^2).
Together, |E I(n)-M(n)|=O(n log^2 n), which proves the theorem.

The bound (d) is the only O(n log^2 n) contribution; it uses only the crude
density bound lambda_s and ignores that S'_s is rarely below S_r when r>>s.

## 2. Exact finite data and the next-order term

`complete_mean(n)` computes E I(n) exactly with O(H^6) rational operations
(see Cost accounting):
pairs inside perfect subtrees use the perfect-tree race sum; pairs with LCA on
the spine group into path profiles (spine prefix, branch depth, perfect
suffix), and one forward visit-probability lattice per profile gives all
endpoint depths at once. Checks (all in `--verify`): equality with the
independent frontier distribution/moment recursion of
`heap_level_inversions.py` (itself checked against factorial brute force for
n<=8) for n<=30 and 7|n<=56; with a pair-by-pair race sum for n<=23 in both
level conventions; binary64 agreement.

Exact finite data (Fraction, every n<=4096; SHA-256 digest in the results):
with G(n)=(F(alpha_n)n^2-E I(n))/n,

| H (2^H<=n<2^{H+1}) | 6 | 8 | 10 | 11 |
|---|---:|---:|---:|---:|
| max abs(E I/n^2-F) | 5.31e-3 | 1.69e-3 | 5.14e-4 | 2.77e-4 |
| min G | 0.1846 | 0.1914 | 0.1937 | 0.1942 |
| max G | 0.4025 | 0.5040 | 0.6055 | 0.6611 |

**Conjectured worst-case second-order scale: Theta(n log n) along non-dyadic
fill fractions (not proved).** The leading-mean proof gives only
O(n log^2 n). Along perfect n (alpha=1) the established expansion gives
F n^2-E I=beta n-kappa log2 n+O(1)=Theta(n), so the claim is not about all n;
it concerns subsequences with fixed non-dyadic alpha, such as alpha=1/3.
The orbit slopes below are numerical (binary64, H<=24), not limits. Exact data
give 0<G(n) for 2<=n<=4096 (E I lies below F n^2), and max G grows by about
0.05 per level;
along perfect n, G->beta=0.19473 as known. But for fixed rational alpha with
an infinite binary expansion, G grows linearly in H (float evaluation of the
exact algorithm, H<=24):

| alpha orbit under doubling | growth of G per level |
|---|---:|
| 1/3, 2/3 | 0.04990 |
| 1/5, 2/5, 3/5, 4/5 | 0.04521 |
| 1/7, 2/7, 4/7 | 0.04676 |
| 3/7, 5/7, 6/7 | 0.03952 |

The increment is identical for alphas in the same doubling orbit and
differs between the two orbits of 7ths. For dyadic alpha, G converges (for
example G->0.3514 along m=2^{H-1}+1). This is consistent with

**Conjecture (digital second-order term).** There are a function psi on
[0,1] with psi(0)=psi(1)=0 and a bounded correction such that
E I(n)=F(alpha_n)n^2-n(sum_{d<H}psi({2^d alpha_n})+O(1)).
Each spine vertex whose subtree is strictly between perfect heights adds
Theta(n) to the deficit, because the clock rates along that spine vertex
differ by a constant factor from the idealized lambda_{r+j}. In particular
E I(n)-F(alpha_n)n^2=O(n log n), and -Theta(n log n) along alpha=1/3.

Evidence: exact finite data plus binary64 evaluation of the exact recursion.
The O(n log n) upper bound would follow from replacing step (d) by a
small-ball estimate for S_s at scale 2^{-r}.

## 3. Height convention (proved, same proof)

If levels are heights above the deepest leaf of the subtree (comparing
r(u)>r(v)), the four class cases contribute
c(4a^2+(1-a)^2+4a(1-a))N^2=c(1+a)^2N^2, so E I_height(n)=cn^2+O(n log^2 n)
for every n. Exact data: |E I_height/n^2-c|<5e-5 at H=12 samples. Thus F-c
is exactly the effect of the depth convention.

## 4. Variance

The Efron-Stein upper bound of the [sharp variance note](sharp-variance-order.md)
uses only S<=mk for a height-k subtree, so Var I(n)=O(n^3) for every complete
shape (proved by that argument; the lower bound has not been re-derived).

**Conjectured limit.** Blocks of height K are of two types: full (bottom on
level H, alpha N 2^{-K} of them) and short (bottom on level H-1,
(1-alpha)N2^{-K-1}). Both see the same upper shift law S_{K+1}. With the
per-n class densities phi_s=alpha 2^{-s}/(1+alpha) (full) and
psi_s=(1-alpha)2^{-s-1}/(1+alpha) (short), a block vertex of local height r
gets the projection f_r(t)=const+sum_s c_rs Surv_s(t), where c_rs is
+phi_s or +psi_s if the block vertex is deeper than that class, minus it if
shallower, and 0 at equal depth. With W^f, W^s the resulting block sums,

$$V_K(\alpha)=\frac{2\alpha\,2^{-K-1}\operatorname{Var}W^f_K
+(1-\alpha)\,2^{-K-1}\operatorname{Var}W^s_K}{1+\alpha},\qquad
V(\alpha)=\lim_K V_K(\alpha).$$

V_K(0)=V_K(1)=v_K exactly (checked). Values (K=14, L=56, binary64, not
certified; V_K is observed increasing with a tail roughly halving per level,
so V_14 is low by an estimated 4e-7 at alpha=1/3; no tail bound is proved):

| alpha | 0 | 0.125 | 0.25 | 1/3 | 0.375 | 0.5 | 0.625 | 0.75 | 0.875 | 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| V_14 | 0.003349 | 0.010446 | 0.013228 | 0.013655 | 0.013576 | 0.012531 | 0.010695 | 0.008422 | 0.005930 | 0.003349 |

The maximum of V_14 is near alpha=1/3, about 4.08v. If V exists, these
values suggest it is a nonconstant periodic function of log2(n+1) with a
larger relative amplitude than F; existence, continuity and nonconstancy of
V are numerical observations here, not proved.

Monte Carlo (exact integer-ticket sampler, seeds 20261130+n, 8000 trials):

| n | alpha | Var/n^3 (MC, +-SE) | V_14(alpha) | mean/n^2 (MC) | F(alpha) |
|---:|---:|---:|---:|---:|---:|
| 4607 | 1/8 | 0.01045 +- 0.00017 | 0.01045 | 0.05191 | 0.05199 |
| 5119 | 1/4 | 0.01282 +- 0.00020 | 0.01323 | 0.06146 | 0.06149 |
| 5460 | 0.3333 | 0.01348 +- 0.00021 | 0.01365 | 0.06280 | 0.06291 |
| 5631 | 3/8 | 0.01347 +- 0.00021 | 0.01358 | 0.06257 | 0.06261 |
| 6143 | 1/2 | 0.01249 +- 0.00020 | 0.01253 | 0.05893 | 0.05898 |
| 6655 | 5/8 | 0.01038 +- 0.00017 | 0.01069 | 0.05259 | 0.05265 |
| 7167 | 3/4 | 0.00818 +- 0.00013 | 0.00842 | 0.04482 | 0.04487 |
| 7679 | 7/8 | 0.00588 +- 0.00010 | 0.00593 | 0.03632 | 0.03635 |
| 8191 | 1 | 0.00331 +- 0.00005 | 0.00335 | 0.02753 | 0.02755 |

Every MC variance is within 2.1 standard errors of V_14, mostly below it,
which is consistent with a negative finite-size correction as in the perfect
case. The H=10 rows (n=1151..2047) are in the MC results file.

Exact variances for 2<=n<=80 (frontier recursion) are in the results; they
lie below V(alpha) with the same shape (for example n=79, alpha=1/4:
0.01200 against V_14=0.01323; n=63, perfect: 0.00302 against v=0.00335).

## 5. CLT

**Conjecture.** Var I(n)/n^3-V(alpha_n)->0 with V continuous and positive
on [0,1], and (I(n)-E I(n))/sqrt(Var I(n)) -> N(0,1) along all n.

Monte Carlo evidence: sample skewness |.|<0.09 and excess kurtosis |.|<0.15
at every sampled n (n=1151..8191, 8000 draws each; the standard errors of
these estimators are about 0.03 and 0.05). Transfer of the [block proof](variance-limit.md):

* Upper-clock removal (Efron-Stein, its equation (1)): transfers; the
  per-vertex bound is shape-free and the O(H) spine vertices add O(n^2H^3).
* Block U-statistic (3): the kernel now depends on the block types; the error
  terms are of the same pair-count form plus O(nH) spine pairs. Needs to be
  rewritten with two block types and checked; not done here.
* Hoeffding projection: for independent non-identical blocks the order-two
  decomposition and the O(M^2) degenerate remainder hold verbatim.
* Iid CLT -> Lindeberg-Feller: summands are bounded and the block variance
  grows like n^3 if V_K(alpha)>0, so Lindeberg holds; since alpha_n has no
  limit, argue along subsequences with alpha_n->alpha, using continuity of
  V_K in alpha (it is rational in alpha for fixed K) and K-uniform errors.
* Positivity: the leaf-projection lower bound must be redone with two
  vertex classes; not done. Numerically V(alpha)>=v on the grid.
* Monotonicity in K (nested sigma-fields) transfers; a geometric tail bound
  for V-V_K does not (the observed rate is 2^{-K}, not 4^{-K}).

## Cost accounting

complete_mean, input the integer n: O(H^4) rational additions/multiplications
for the spine profiles (O(H) LCAs on the spine, O(H) profiles each, an O(H^2)
lattice per profile), plus O(H) calls to perfect_mean_by_pairs on perfect
subtrees of height k<=H at O(k^5) operations each, so O(H^6) operations in
total. Subtree sizes are computed per spine vertex from array-index intervals
in O(H) steps each; there is no Theta(n) preprocessing (an earlier version
built an n-entry size array; corrected after the 2026-11-30 audit, finding F1).
Space: O(H^2) for the lattices plus the path-state memo inside
perfect_mean_by_pairs. These are arithmetic-operation counts; rational
operands grow with H (denominators divide products of rate sums; a
4096-node mean has about 350 digits), and bit costs are not bounded here. The sampler uses a Fenwick tree: O(n log n) word
operations per draw, exact integer tickets.

## Reproduction

```sh
python3 -m inversions.incomplete_trees --verify
python3 -m inversions.incomplete_trees --exact-max 4096 --orbits \
  --variance-alphas 24 --block-height 14 --cutoff 56 \
  --exact-variance $(seq 2 80) > inversions/results/incomplete-trees.json
python3 -m inversions.incomplete_trees --trials 8000 \
  --mc 1151 1279 1364 1535 1791 2047 4607 5119 5460 5631 6143 6655 7167 7679 8191 \
  > inversions/results/incomplete-trees-mc.json
```

The MC run used seed 20261130+n per n, so per-n results are reproducible in
any grouping. Floats are binary64 and not certified; exact means and
variances are Fractions.

## Review and next obligation

No independent review. Obligations: (1) independent check of the section 1
proof, in particular the coupling bound and the class-depth table;
(2) prove O(n log n) and the digital second-order conjecture;
(3) rewrite the block approximation with two block types to turn the
variance and CLT conjecture into a theorem, including positivity of V and a
tail bound for V-V_K; (4) certified enclosures of D and A.
