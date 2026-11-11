# Computing the mixed variance correction without enumerating vertices

The [second-order decomposition](second-order-decomposition.md) leaves

$$a_h=\operatorname{Cov}(I_h,W_h)/(n+1)-(n+1)v_h$$

as one of two terms needed for a second-order variance coefficient. The
previous computation enumerated eligible vertex pairs relative to a marked
root path. The new calculation computes the same certified finite-height
quantity using only height indices. It does not prove convergence of a_h,
b_h, or their combination.

For spectral cutoff L, the mixed covariance requires O(L h^4+hL^2+L^2)
arithmetic operations, independently of n=2^{h+1}-1 except through h and
integer sizes. The separate recursive v_h computation uses O(hL^2) operations.
Thus the full report costs O(Lh^4+hL^2+L^2) arithmetic operations. These are
arithmetic-operation counts, not bit-complexity or constant-memory claims.

## 1. Integrate all endpoint comparisons in one two-path race

Fix LCA height ell. After deleting the common path, each private path visits
heights ell-1,...,0. One path is marked; its rates receive a tilt t at heights
j,...,ell-1, where j is its last intersection with the root path of a marked
vertex. The other path retains its original rates.

Let R[i,b] be the probability of reaching the state in which the next marked
clock is at height i and the next unmarked clock is at height b. Initialize
R[ell-1,ell-1]=1. Each transition has the usual positive exponential-race
weights. Define F[i,b] as the probability flux from this state through
completion of the unmarked clock b. Then

$$P_{ell,j,t}[a,b]=\sum_{i=a}^{ell-1}F[i,b]
=\Pr\{T_{\rm unmarked,b}<T_{\rm marked,a}\}.$$

For each b, the crossing states in this sum are disjoint; they exhaust the
cases where b finishes while a has not finished. Computing the reach matrix
and its cumulative flux gives every endpoint comparison in O(ell^2) operations.
The process may be discarded after either path completes height zero, since
all required crossings before the other endpoint have already been recorded.

## 2. Count intersections symbolically

Fix a canonical marked vertex z of height r. Only LCAs on its strict ancestor
path can affect a pair comparison under the tilt: common clocks cancel, and
LCAs off that path have no marked private clock. At each height ell>r there
is exactly one such LCA. One endpoint lies in its child subtree toward z,
the other in the opposite child subtree.

Write m for the height of the endpoint in the marked child subtree, o for
the other height, and j for the last shared height with z's root path. The
unmarked endpoint has 2^(ell-1-o) choices. The marked endpoint multiplicity is

$$M_r(m,j)=\begin{cases}
2^{r-m},&j=r,\ m\le r,\\
1,&j=m>r,\\
2^{j-m-1},&j>\max(r,m).
\end{cases}$$

The first case allows either branch below z. The third chooses the single
branch that leaves z's path. These cases partition all endpoints in the marked
child subtree; no actual vertex needs to be constructed.

Put Delta P=P_(ell,j,t)-P_(ell,0,0). If m>o the inversion probability changes
by Delta P[m,o]; if m<o it changes by -Delta P[m,o], because the desired event
is its complement. Equal-height endpoints contribute zero. Thus the tilted
change in the mean is exactly

$$D_r(t)=\sum_{ell=r+1}^h\sum_{j=r}^{ell-1}
\sum_{m=0}^j\sum_{\substack{0\le o<ell\\o\ne m}}
M_r(m,j)2^{ell-1-o}\operatorname{sgn}(m-o)\Delta P[m,o].$$

For j>r the multiplicity is independent of r. Precompute that divergence sum
for each ell,j and one terminal sum for j=r; suffix sums over j supply all r.
There are sum_{ell=1}^h ell^3=(h(h+1)/2)^2 two-path states per spectral
frequency. The endpoint aggregation has the same O(h^4) order.

## 3. Recover the mixed covariance

If g_(h,r,L)(x)=constant+sum_k c_(r,k) exp(-lambda_k x), exponential tilting gives

$$\operatorname{Cov}(I_h,W_{h,L})=
\sum_{r=0}^h2^{h-r}\sum_{k=0}^L c_{r,k}
\left(\prod_{a=r}^h\frac{\lambda_a}{\lambda_a+\lambda_k}\right)D_r(\lambda_k).$$

This is the previous mixed-covariance identity with D_r evaluated by the
compressed race. Positive race transitions and outward interval operations
certify the finite calculation. The previously proved path-cutoff error is
added explicitly; cancellation of the two large terms defining a_h is handled
by interval subtraction, not floating-point rounding.

## Verification and scope of the advance

The verifier compares 675 entries of the new cumulative-flux matrices with
separate endpoint race recurrences. Through height 5 it compares every tilted
mean change with explicit marked-vertex pair enumeration, and the full mixed
covariance with the older implementation using exact fractions. It also
checks dyadic enclosures against these exact answers. The older mixed-covariance
method has a separate entire-frontier verification at seven nodes.

The committed schedule extends certified finite a_h values from n=511 to
n=8,589,934,591. The large trees are represented by their heights, not built.
The final interval is

$$-0.0387177244040605<a_{32}<-0.0387177244040604.$$

This is an enclosure for a_32, not for lim a_h. The sequence's apparent
convergence cannot certify a limiting coefficient without an analytic tail
bound. Nor does computing a_h alone determine gamma: convergence and the
limit of the quadratic residual variance b_h remain to be controlled.
The immediate analytic target is cancellation and summable tails in the
height-index expression above, followed by an analogous residual calculation.

```sh
python3 -m inversions.mixed_covariance --verify
python3 -m inversions.mixed_covariance --verify --extended > inversions/results/mixed-covariance-extended.json
```

The extended schedule uses L=112, 256 bits for h=8,10,...,20 and L=160,
320 bits for h=24,28,32. It reports deterministic state counts and certificate
endpoints; wall-clock timings are deliberately not stored as mathematical evidence.
