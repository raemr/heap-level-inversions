# A positive single-series reduction for the mean coefficient

**Update:** the former open sign condition and identity s=delta are now
proved in [transport-sign](transport-sign.md), with a rational certificate.
Statements below describing that identity as open record the earlier stage.
The new proof awaits independent review.

This note reduces the earlier three-index q-series for c to one positive
series. The same cancellation gives a positive single finite sum for c_(K,K),
and hence a double finite sum for E[I_h]. These are genuine eliminations of
summation indices. They are not an elementary evaluation or a single-product
formula for c, and do not simplify the full inversion generating polynomial.

Throughout q=1/2, Q_m=(q;q)_m, Q_infinity=(q;q)_infinity, and

$$(a;q)_m=\prod_{j=0}^{m-1}(1-aq^j),\qquad b_k=2^k-1.$$

## 1. The reduction

Define the positive terms

$$\boxed{t_k=
\frac{q^{k+2+\binom{k}{2}}\,Q_\infty\,
 b_k^{k-1}(-q/b_k;q)_{k-1}}
 {Q_{k-1}Q_{k+1}(-b_k;q)_\infty},\qquad k\ge1.}$$

Then

$$\boxed{c=\sum_{k=1}^\infty t_k.}$$

Every factor is positive. In particular, the alternating partial-fraction
cancellations of the old formula have been evaluated symbolically.
The first terms are approximately

| k | t_k |
|---:|---:|
| 1 | 0.0201873680004300837 |
| 2 | 0.0056169448647875376 |
| 3 | 0.0013237265534144741 |
| 4 | 0.0003152750821439085 |

For a finite path cutoff K, put

$$\boxed{t_{k,K}=
\frac{q^{k+2+\binom{k}{2}} Q_{K+1}^2
 b_k^{k-1}(-q/b_k;q)_{k-1}}
 {Q_{k-1}Q_{k+1}Q_{K-k}(-b_k;q)_{K+1}},\quad 1\le k\le K.}$$

The exact finite formulas are

$$c_{K,K}=\sum_{k=1}^K t_{k,K},\qquad
\boxed{\mathbb E I_h=2^{h+2}\sum_{K=0}^{h-1}2^K\sum_{k=1}^K t_{k,K}.}$$

The empty K=0 sum is zero. All finite terms are rational; the number of
summation indices is reduced from three to two in the finite mean. Products
still have lengths depending on the indices, so no constant-time evaluation
claim follows from this notation.

## 2. Proof by finite q-Chu–Vandermonde summation

Write p_r=q^(r+1), lambda_j=2^(j+1)-1, and use the previously derived
infinite-path survival coefficients

$$a_{r,k}=\frac{(-1)^{k-r}q^{\binom{k-r+1}{2}}}
 {(1-q^{k+1})Q_rQ_{k-r}}.$$

If L_s(lambda_k) is the Laplace transform of the independent path starting
at height s, the [earlier mean series](../../inversions/notes/mean-q-series.md) reads

$$c=\sum_{k\ge1}\sum_{s=0}^{k-1}p_s L_s(\lambda_k)
                  \sum_{r=s+1}^{k}p_r a_{r,k}.$$

Reordering is legitimate: |a_(r,k)| is at most a constant times
q^binom(k-r+1,2), uniformly in r; the geometric p_r p_s weights then give
absolute convergence, even before cancellation.

The finite q-binomial identity gives

$$\sum_{r=0}^k p_r a_{r,k}z^r=
\frac{q^{k+1}}{Q_{k+1}}\prod_{j=0}^{k-1}(z-q^j).$$

Taking a partial coefficient sum (or applying q-Pascal) yields, for s<k,

$$\sum_{r=s+1}^k p_r a_{r,k}
=\frac{(-1)^{k-s+1}q^{k+1+\binom{k-s}{2}}}{Q_{k+1}}
 {k-1\brack s}_q.$$

Also, directly from the product for the Laplace transform,

$$L_0(\lambda_k)=\frac{Q_\infty}{(-b_k;q)_\infty},\qquad
\frac{L_s(\lambda_k)}{L_0(\lambda_k)}=
\frac{(-b_k;q)_s}{Q_s}.$$

Substitution leaves, at each k, the prefactor

$$\frac{(-1)^{k+1}q^{k+2+\binom k2}L_0(\lambda_k)}{Q_{k+1}}$$

times the terminating sum

$$\sum_{s=0}^{k-1}\frac{(q^{1-k};q)_s(-b_k;q)_s}{Q_s^2}q^s
={}_2\phi_1(q^{1-k},-b_k;q;q,q)
=\frac{(-b_k)^{k-1}(-q/b_k;q)_{k-1}}{Q_{k-1}}.$$

The last equality is the classical **second q-Chu–Vandermonde sum**,
[DLMF 17.6.3](https://dlmf.nist.gov/17.6.E3). The two signs cancel and give t_k.
This classical identity is the tool used here; no novelty claim is made for it.

For finite paths the survival coefficient changes by a factor independent of r:

$$a_{r,k}^{(K)}=a_{r,k}\frac{Q_{K+1}}{Q_{K-k}}.$$

The ratio L_s^(K)/L_0^(K) stays (-b_k;q)_s/Q_s, while
L_0^(K)=Q_(K+1)/(-b_k;q)_(K+1). Thus exactly the same terminating identity
proves the finite formula, without an asymptotic argument.

## 3. Positivity, monotonicity, and a rigorous tail

For fixed k, the finite terms increase to t_k. Indeed,

$$\frac{t_{k,K+1}}{t_{k,K}}=
\frac{(1-q^{K+2})^2}
 {(1-q^{K-k+1})(1+b_kq^{K+1})}>1.$$

To check the sign, put x=q^(K+1). Numerator minus denominator is
(q^2+b_k q^(-k))*x^2>0; their linear terms agree because q=1/2.
Taking K to infinity gives t_k. This proves termwise positivity of the
finite-cutoff deficit; it does not by itself sum the separate beta coefficient.

For a stable product form let x=q^k and set

$$A_k=\prod_{j=1}^{k-1}\left(1+\frac{q^{k+j}}{1-x}\right),\quad
B_k=\prod_{j=1}^{k}\left(1+\frac{q^j}{1-x}\right),\quad
C_k=(-(1-x);q)_\infty.$$

Reflecting the first k factors of (-b_k;q)_infinity gives

$$t_k=\frac{q^{2k+2}}{1-x}\frac{Q_\infty}{Q_{k-1}Q_{k+1}}
       \frac{A_k}{B_kC_k}.$$

Here A_k/B_k<=1, C_k>=1, 1/(1-x)<=2, and
Q_infinity/(Q_(k-1)Q_(k+1))<=1/Q_infinity. Moreover,

$$Q_\infty\ge(1-q)(1-q^2)
\left(1-\sum_{j=3}^\infty q^j\right)=\frac9{32}.$$

Consequently

$$0<t_k\le\frac{16}{9}4^{-k},\qquad
\boxed{0<c-\sum_{k=1}^N t_k\le\frac{16}{27}4^{-N}.}$$

The bound is deliberately simple, rather than optimized.

## 4. The outer tail recovers the logarithmic coefficient

The same stable products show

$$\lim_{k\to\infty}4^k t_k
=\frac{q^2}{Q_\infty(-q;q)_\infty(-1;q)_\infty}
=\frac{Q_\infty}{8(q^2;q^2)_\infty^2}
=\frac{3\kappa}{8}.$$

For the middle equality use (-1;q)_infinity=2(-q;q)_infinity and
Q_infinity*(-q;q)_infinity=(q^2;q^2)_infinity. The final equality is the
[existing product for kappa](../../inversions/notes/kappa-product.md). Dominating by the preceding
geometric bound then gives

$$\boxed{\sum_{k>N}t_k\sim\frac{\kappa}{8}\,4^{-N}.}$$

Thus the already known logarithmic mean coefficient also controls the tail
of this new spectral series. This observation does not reprove the logarithmic
term in E[I_h] without the finite-height analysis.

## 5. Exact checks and certificate

Run

```sh
python3 -m repair.compact_mean --verify > repair/results/compact-mean.json
```

The script uses standard-library integer/rational arithmetic. It checks each
of the 78 grouped spectral identities through K=12 against the unreduced
three-index expression, all finite cutoff totals through K=12, and exact
means through height 10 against the independent race calculation. It also
checks finite-term monotonicity and two independent interval settings.

For infinite products, the fixed-point certificate encloses all rounding
errors. With Q_N=product_(j=1)^N(1-q^j),
Q_N*(1-q^N)<=Q_infinity<=Q_N. For a positive-product tail with sum u<1,
1<=product(1+u_j)<=1/(1-u). Combining these with the explicit series tail
certifies the value; the recorded 80-term result includes

$$0.027545071034416881641523702178225211546565924472
<c<
0.027545071034416881641523702178225211546565924473.$$

The extra digits are a cross-check of the reduction, not the research objective.

## 6. What remains open

This reduces c and the finite mean. It does not yield an elementary value or
single-product evaluation of c. No comparable reduction for beta or v has
been established. The full finite generating polynomial still uses its
frontier recurrence.

For the separate swap coefficient s, the proposed equality s=delta from the
[closed-form status note](closed-form-status.md) remains unproved. In particular,
no finite numerical check of the transport sign pattern is promoted to a proof
for all heights. A sufficient remaining inequality is a_(i,j)>=a_(j,i) for
all j>=i+2: after reciprocal cancellation, balance across each cut forces the
adjacent residual flow to point downward. In every finite collapsed matrix,
long upward jumps can then be paired with adjacent downward paths to form
interval cycles. These attain the downward-count bound. Passing to the
coarsening limit would prove s=delta, but the inequality itself is still needed.
