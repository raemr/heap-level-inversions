# A certified enclosure for the variance coefficient

The block-limit coefficient now has a certified enclosure:

$$\boxed{0.003348930699892714<v<0.003348930699892715.}$$

Both numerical rounding and the two analytic truncations are included. The
certificate depends on the block-limit theorem and its previously proved error
bounds; it is not an independent proof of that theorem. A faster exact
recurrence makes a large block cutoff practical and the subsequent [increment argument](variance-tail.md) improves
the tail to O(4^{-K}).

## 1. Finite exponential coefficients

Fix K<L. Cut all infinite paths in g_{K,r} at L, and omit outside heights s>L.
With a_j=lambda_j and finite survival coefficients A_{s,j}^{(L)}, the resulting
function has the form

$$g_{K,r}^{(L)}(t)=\text{constant}+\sum_{j=0}^L c_{r,j}e^{-a_jt},$$

$$c_{r,j}=\left(\sum_{r<s\le j}2^{-s-1}A_{s,j}^{(L)}
-\sum_{0\le s<r}2^{-s-1}A_{s,j}^{(L)}\right)
\prod_{i=K+1}^L\frac{\lambda_i}{\lambda_i+a_j}.$$

The coefficients are signed. The constant terms can be omitted throughout,
because their contribution to the whole tree functional is deterministic.

## 2. Recursion over subtrees instead of endpoint pairs

For a subtree of height k<=K, let V_k(t) be the sum of the above nonconstant
functions evaluated at t plus its local clock paths. Define coefficient arrays
by

$$E[V_k(t)]=\sum_a m_{k,a}e^{-a t},\qquad
\operatorname{Var}(V_k(t))=\sum_{a,b}C_{k,a,b}e^{-(a+b)t}.$$

Indices a,b range over lambda_0,...,lambda_L; the second sum is ordered.
Initialize m_{-1,a}=C_{-1,a,b}=0. With lambda=lambda_k, put

$$D_{k,a}=c_{k,a}+2m_{k-1,a},\qquad
m_{k,a}=\frac{\lambda}{\lambda+a}D_{k,a}.$$

Condition on the root clock X~Exp(lambda). The two child functionals are
conditionally independent. The conditional variance contributes twice the
child variance, and the variance of the conditional mean contributes the
exponential covariance. Thus

$$\boxed{C_{k,a,b}=\frac{2\lambda}{\lambda+a+b}C_{k-1,a,b}
+D_{k,a}D_{k,b}\frac{\lambda ab}
{(\lambda+a+b)(\lambda+a)(\lambda+b)}.}$$

The second factor is exactly
E[e^{-(a+b)X}]-E[e^{-aX}]E[e^{-bX}], written without subtracting near-equal
numbers. Therefore

$$v_{K,L}=2^{-K-1}\sum_{a,b}C_{K,a,b}.$$

Only the upper triangle is stored; off-diagonal terms are doubled. This uses
O(K L^2+L^2) arithmetic operations and O(L^2) memory, instead of classifying
all endpoint-height/LCA combinations. This is a moment recursion for the
existing formula, not a new probabilistic method.

## 3. Rigorous arithmetic and all errors

`variance_certificate.py` represents every interval by integer endpoints on a
2^{-B} grid. Addition is exact. Multiplication takes all four endpoint products
and rounds the extrema outward; multiplication by a rational factor likewise
rounds outward and handles negative factors. It does not assume positive
survival coefficients or covariance-matrix entries.

The resulting interval encloses v_{K,L}. Add the path truncation error

$$e_{K,L}=8\,2^{\lceil(K+1)/2\rceil}\epsilon+2^{K+1}\epsilon^2,
\qquad \epsilon=(2\lambda_{K+1}+1/2)2^{-L}.$$

The power of two bounds sqrt(2^{K+1}) upward, keeping the error rational.
Finally add min(2^{-K-1}(2K^2+9K+15), (28232/3)*4^{-K}) only to the
upper endpoint, since v>=v_K.
The output stores exact rational endpoints and each error component.

Defaults K=48, L=176, B=320 give the sharper outward-rounded enclosure

$$0.003348930699892714548985998<v<0.003348930699892714548986117.$$

It implies the shorter enclosure displayed at the top.
The block-tail error, rather than roundoff, controls the final width.

```sh
python3 -m inversions.variance_certificate --verify
```

The stored result is `results/variance-certified.json`. Tests compare this
recurrence, using exact fractions, with the independent endpoint-pair Laplace
calculation for six small (K,L) choices. Two are additionally checked against
the clock-forest race method. Dyadic intervals at two precisions must contain
the exact answers, and signed interval operations have separate exact checks.
