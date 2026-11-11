# Generating functions, recurrences, and closed-form status

**Update:** the former open sign condition and identity s=delta are now
proved in [transport-sign](transport-sign.md), with a rational certificate.
Statements below describing that identity as open record the earlier stage.
The new proof awaits independent review.

This note separates three objects that should not be conflated: the exact
finite distribution of I, asymptotic coefficients describing its moments,
and the separate arbitrary-swap repair statistic S. It also records two
nonrecursive rank formulas derived during the closed-form investigation.

## 1. We do not have a finite-parameter formula for the full I distribution

Define the counting polynomial and probability generating function by

$$P_h(z)=\sum_{A\text{ valid heap}}z^{I(A)},\qquad
G_h(z)=\frac{P_h(z)}{P_h(1)}=\mathbb E[z^{I_h}].$$

The coefficient of z^k in P_h is the number of heaps with k cross-level
inversions. The exact frontier algorithm computes these coefficients by
recurrence. For a perfect binary tree, let r_d count assigned nodes at depth d:

$$Q(\mathbf r+\mathbf e_d;z)\mathrel{+}=
(2r_{d-1}-r_d)z^{\sum_{j>d}r_j}Q(\mathbf r;z),$$

starting after the root with Q((1,0,...,0);z)=1. The final polynomial is
Q((1,2,4,...,2^h);z). Here Q is the frontier-state polynomial, not a constant.

This is an exact recurrence, not a compact closed form. Unrolling it into a
sum over feasible depth words is an explicit finite path sum, but merely
unrolling a recurrence is not a substantive closed-form simplification.

At n=7, P(z)=48+24z+8z^2. The special values have classical product formulas:

$$P_h(0)=\prod_{d=0}^h(2^d)!,\qquad
P_h(1)=\frac{n!}{\prod_{j=0}^h(2^{j+1}-1)^{2^{h-j}}}.$$

The exact degree is the [maximum-inversion formula](maximum-inversions.md).
These special values and the degree do not give all coefficients.

One specific product class is ruled out already at seven nodes: z^2+3z+6
has roots (-3 +/- i*sqrt(15))/2 of modulus sqrt(6), not roots of unity.
Thus P_h cannot in general be a scalar/monomial times a product or quotient
of the ordinary z-integers [m]_z=(1-z^m)/(1-z), including q-factorial hook
products. This excludes that class only, not every conceivable closed form.

## 2. The asymptotic constants are not parameters of G_h

They appear in

$$\mathbb E I_h=cn^2-\beta n+\kappa\log_2n+O(1),\qquad
\operatorname{Var}(I_h)\sim vn^3.$$

Even knowing all four does not determine the exact distribution. The link to
the probability generating function is through derivatives:

$$\mathbb E I_h=G_h'(1),\quad
\operatorname{Var}(I_h)=G_h''(1)+G_h'(1)-G_h'(1)^2.$$

| Quantity | Exact representation established | Classification |
|---|---|---|
| Full P_h(z) or G_h(z) | Frontier recurrence | No compact closed form established |
| Finite E[I_h] | Positive double finite sum of explicit products | Nonrecursive finite formula |
| c | Positive single q-series, reduced from three indices | Compact summation reduction; no single-product evaluation established |
| beta | Absolutely convergent series of explicit finite race terms | Exact analytic series; no compact reduction established |
| kappa | Single product ratio / one q-gamma value | Compact special-function form, not elementary |
| v | Convergent block-covariance series | Exact analytic representation; efficient evaluation uses a recurrence |
| mu, misplaced-element fraction | Explicit absolutely convergent series below | Nonrecursive analytic series, not a compact special-function evaluation |
| s, minimum arbitrary-swap coefficient | Limit of finite cycle LP values with effective tail | Certified computable constant; no compact closed form proved |

An infinite series is an exact formula, and can define a standard special
function, but it should not automatically be advertised as an elementary or
compact closed form. A numerical certificate is different again: it brackets
the number rigorously without simplifying its symbolic representation.

## 3. The logarithmic coefficient is one q-gamma value

The existing product formula is

$$\kappa=\frac{(q;q^2)_\infty}{3(q^2;q^2)_\infty},\qquad q=1/2.$$

The standard q-gamma definition, for 0<Q<1, is

$$\Gamma_Q(z)=(1-Q)^{1-z}\frac{(Q;Q)_\infty}{(Q^z;Q)_\infty}.$$

Taking Q=q^2=1/4 and z=1/2 gives

$$\boxed{\kappa=\frac{\sqrt3}{6\,\Gamma_{1/4}(1/2)}.}$$

This is an equivalent standard-function notation for the previous product,
not a newly identified numerical value or an elementary evaluation.
Reference: [DLMF 5.18](https://dlmf.nist.gov/5.18), q-gamma definition.

## 4. The finite mean of I already has a nonrecursive formula

Let lambda_j=2^{j+1}-1 and

$$a_{r,k}^{(K)}=\prod_{\substack{j=r\\j\ne k}}^K
\frac{\lambda_j}{\lambda_j-\lambda_k},\qquad
p_{rs}^{(K)}=\sum_{k=r}^K a_{r,k}^{(K)}
\prod_{j=s}^K\frac{\lambda_j}{\lambda_j+\lambda_k}.$$

The first coefficient is a finite product, and the second formula contains
only finite products and sums. The exact expectation is

$$\boxed{\mathbb E I_h=
\sum_{K=0}^{h-1}\sum_{r=1}^{K}\sum_{s=0}^{r-1}
2^{h+K-r-s}p_{rs}^{(K)}.}$$

The later [compact mean reduction](compact-mean.md) evaluates two of the
three indices in c_(K,K), leaving a positive single finite sum for that
coefficient and a double finite sum for E[I_h].

No values at smaller h need to be supplied. This is a legitimate explicit
finite formula, although its number of terms grows with h. The positive
race recurrence is still preferable for some certified computations because
the product formula has alternating signs.

Similarly, c is the exact convergent limit series with infinite path factors,
and beta=2*sum_(K>=0)2^K(c-c_(K,K)). Substituting the finite product expressions
removes any recurrence from beta's definition, but has not produced a compact
product or one standard-function value. See the existing
[q-series note](../../inversions/notes/mean-q-series.md) and [mean correction](../../inversions/notes/mean-correction.md).

## 5. A finite rank-distribution formula on any rooted tree

Fix any rooted tree with n distinct labels, uniformly among its heap labelings.
For a vertex v, let t_0,...,t_d be the subtree sizes along its root-to-v path,
including both endpoints. These sizes are distinct. Put

$$b_i=\prod_{j\ne i}\frac{t_j}{t_j-t_i}.$$

Then its label R_v=A(v) has the exact tail formula

$$\boxed{\Pr(R_v>k)=\sum_{i=0}^{d}b_i
\frac{\binom{n-k}{t_i}}{\binom{n}{t_i}},\qquad 0\le k\le n,}$$

where a binomial coefficient is zero if its top argument is smaller than its
bottom argument. This is an explicit finite sum, with no rank-distribution
recurrence. Individual summands may be negative; the total is a probability.

**Derivation.** The clock completion time at v has survival function
sum_i b_i exp(-t_i*x). From the exponential race, the global ordered completion
times are the order statistics of n iid Exp(1) samples, independently of the
heap labeling. Write z=exp(-x). If R_v=r, the probability of completion later
than x is the probability that fewer than r of those samples have completed:

$$\Pr(T_v>x)=\sum_{k=0}^n\Pr(R_v>k)\binom nk(1-z)^kz^{n-k}.$$

On the other hand, for any integer 0<=t<=n,

$$z^t=\sum_{k=0}^n
\frac{\binom{n-k}{t}}{\binom nt}\binom nk(1-z)^kz^{n-k}.$$

This identity follows from binom(n,k)*binom(n-k,t)/binom(n,t)=binom(n-t,k)
and the binomial theorem. Compare coefficients in this Bernstein basis to
obtain the rank tail formula.

There is an even simpler product for the expected rank:

$$\boxed{\mathbb E R_v=(n+1)\left(1-\prod_{i=0}^{d}\frac{t_i}{t_i+1}\right).}$$

Indeed, 1-exp(-T_v), conditional on R_v=r, is the rth order statistic of n
uniform samples and has mean r/(n+1). Also E[exp(-T_v)] is the product of
the exponential-clock Laplace transforms t_i/(t_i+1).

On a perfect binary tree, for a vertex of height s above the leaves,

$$\mathbb E R_{h,s}=(n+1)\left[1-(q^{s+1};q)_{h-s+1}\right],\qquad q=1/2.$$

These applications of elementary order-statistic and partial-fraction facts
are useful explicit formulas; no priority claim is made.

## 6. Direct finite means for level misplacements

For a perfect tree, let T_(h,s)(k) denote the rank-tail formula in section 5
with path sizes lambda_s,...,lambda_h. Then

$$\mathbb E M_h=n-\sum_{s=0}^h2^{h-s}
\left[T_{h,s}(2^{h-s}-1)-T_{h,s}(2^{h-s+1}-1)\right],$$

$$\mathbb E D_h=\sum_{s=1}^h2^{h-s}T_{h,s}(2^{h-s+1}-1).$$

D_h counts elements that must move deeper. These formulas evaluate finite
means without enumerating transport matrices. They match the previously
computed exact E[M_h] through n=63, and the script records exact values through
n=511. This does not give E[S_h]: D_h is a lower bound, not generally equal to S_h.

## 7. Explicit series for mu and the candidate for s

At q=1/2, write

$$a_{r,k}=\frac{(-1)^{k-r}q^{(k-r)(k-r+1)/2}}
{(1-q^{k+1})(q;q)_r(q;q)_{k-r}},\qquad
\mathcal T_r(x)=\sum_{k=r}^{\infty}a_{r,k}x^{2^{k+1}-1}.$$

This is the explicit infinite-path survival function at x=exp(-time).
The coefficients have a uniform summable bound in k-r, so the formulas below
are absolutely convergent after including the geometric outer weights.
With p_r=2^{-r-1},

$$\boxed{\mu=1-\sum_{r=0}^{\infty}p_r
\left[\mathcal T_r(1-2^{-r-1})-\mathcal T_r(1-2^{-r})\right].}$$

Thus mu has a fully explicit nonrecursive series. The limiting downward-moving
fraction has the simpler exact series

$$\delta=\sum_{r=1}^{\infty}p_r\mathcal T_r(1-2^{-r}),\qquad \delta\le s.$$

The certified constructions suggest s=delta, but that equality is **not proved**.
The finite certificate and level-tail bound show their difference is very small;
they cannot by themselves establish that it is exactly zero.

A sufficient structural condition would be a proof that for the infinite
transport matrix, residual flow after reciprocal two-cycles goes only one
step downward in height or multiple steps upward. Then interval cycles attain
the downward-count lower bound. The numerical sign pattern is not a substitute
for that proof. We therefore do not label this candidate series a closed form
for s.

## 8. Outcome of this closed-form search

Found: the q-gamma restatement for kappa; explicit node-rank tails and a product
for expected node rank; direct finite formulas for E[M_h] and E[D_h]; and a
clear nonrecursive series for mu. The exact finite mean of I was already
available as a sum of products.

Subsequent progress: the [compact mean reduction](compact-mean.md) collapses
c to one positive q-series and the finite mean to two summation indices,
using the classical q-Chu–Vandermonde identity. Its series-tail coefficient
is kappa/8.

Not established: elementary evaluations of c, beta, kappa, v, mu or s;
single-product reductions for c, beta or v; a compact formula for the full
inversion generating polynomial; or the conjectured s=delta simplification.
No claim is made that such forms are impossible.

Reproduce the new finite formulas and independent checks:

```sh
python3 -m repair.closed_forms --verify > repair/results/closed-forms.json
```

Checks cover every vertex/rank threshold in every heap through n=8, weighted
depth-word means through n=15, independent clock-race means through height 7,
and agreement with the existing matrix-DP misplacement means through n=63.
