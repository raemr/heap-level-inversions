# A product expansion for the mean constant

Let lambda_j=2^{j+1}-1 and S_r^(K)=sum_{j=r}^K Exp(lambda_j), with independent
copies used in comparisons. Partial fractions of the Laplace transform give

$$\Pr(S_r^{(K)}>t)=\sum_{k=r}^K A_{r,k}^{(K)}e^{-\lambda_k t},\qquad
A_{r,k}^{(K)}=\prod_{\substack{j=r\\j\ne k}}^K
\frac{\lambda_j}{\lambda_j-\lambda_k}.$$

Integrating this survival function against the law of the other path yields

$$p_{rs}^{(K)}=\Pr((S_s^{(K)})'<S_r^{(K)})
=\sum_{k=r}^K A_{r,k}^{(K)}
\prod_{j=s}^K\frac{\lambda_j}{\lambda_j+\lambda_k}.$$

This is an explicit finite alternating-product expression, independently
checked against the positive phase-race recurrence using exact fractions.

## Infinite coefficients simplify at q=1/2

Write (a;q)_m=product_{j=0}^{m-1}(1-aq^j), and put q=1/2 and t=k-r.
Factoring the powers of two in each rate difference gives

$$A_{r,k}^{(K)}=
\frac{(-1)^t q^{t(t+1)/2}(q^{r+1};q)_{K-r+1}}
{(1-q^{k+1})(q;q)_t(q;q)_{K-k}}.$$

Since (q^{r+1};q)_infinity/(q;q)_infinity=1/(q;q)_r, its limit is especially
simple:

$$\boxed{A_{r,k}=\frac{(-1)^{k-r}q^{(k-r)(k-r+1)/2}}
{(1-q^{k+1})(q;q)_r(q;q)_{k-r}}.}$$

The other factor is the Laplace product

$$L_s(\lambda_k)=\prod_{j=s}^{\infty}\frac{\lambda_j}{\lambda_j+\lambda_k}
=\frac{(q^{s+1};q)_\infty}
{((2-q^{-k-1})q^{s+1};q)_\infty}.$$

Hence the mean constant has the explicit q-series representation

$$\boxed{c=\frac14\sum_{r=1}^{\infty}\sum_{s=0}^{r-1}q^{r+s}
\sum_{k=r}^{\infty}A_{r,k}L_s(\lambda_k),\qquad q=\tfrac12.}$$

No reduction of this expression to a single standard special function or an
elementary constant is established here. This is an attempted and derived
analytic form, rather than an assertion that no closed form exists.

## Convergence and conditioning

Let C=(q;q)_infinity>0. Uniformly in K>=k>=r, the finite coefficients satisfy

$$|A_{r,k}^{(K)}|\le\frac{q^{(k-r)(k-r+1)/2}}{(1-q)C^2}.$$

The bound is summable over k-r, and Laplace factors are at most one. Dominated
convergence therefore justifies the K-limit for each pair and, after applying
the summable outer weights, the displayed series for c. The coefficients have
supergeometrically decreasing absolute tails. They are not all bounded by two:
A_{1,1}=8/3, and A_{r,r}=1/(q;q)_{r+1} tends to approximately 3.46275.
Bounded absolute coefficients support stable summation in absolute error;
they do not alone prove a relative condition bound for very small probabilities.

An exact expression also does not eliminate floating-point error automatically.
For certification we retain the nonnegative phase recurrence and evaluate it
with directed rounding in fixed-point integer arithmetic, avoiding cancellation.

## Certified numerical enclosure

Every finite-race probability is enclosed between integers divided by 2^B.
At a transition of rates a,b, the lower endpoint is the floor of the positive
weighted sum divided by a+b, and the upper endpoint is its ceiling. Induction
therefore encloses the exact probability at every state. The final weighted
sum is rounded outward, then enlarged by the previously proved truncation
bound B_R+min(2^{1-K},R(R+1)/(6*4^K)) from the
[mean correction](mean-correction.md), rounded outward exactly.

With R=26, K=80 and B=160, the resulting outward-rounded decimal bounds are

$$\boxed{0.027545071034415858\ <\ c\ <\ 0.027545071034417882.}$$

The stored rational endpoints are the actual enclosure; the printed decimals
are rounded farther outward. Both truncation and arithmetic rounding are
included. Older float-only result files remain labeled as such.

```sh
python3 -m inversions.mean_products --verify
```

Tests compare every finite-product probability for 0<=s<r<=K<=8 with the exact
phase recurrence, and check that dyadic intervals contain those exact values.
The result is recorded in `results/mean-certified.json`.

The verification also evaluates the boxed infinite-coefficient q-series directly
using 70-digit Decimal arithmetic and q-Pochhammer products, at two cutoffs.
Both values must lie inside the independently certified interval and agree to
1e-18. This is an end-to-end numerical check, not the enclosure's proof. The
refined evaluation is approximately 0.0275450710344168816415.
