# The logarithmic term in the mean

For unit weights on perfect binary trees, the mean sharpens to

$$\boxed{E I_h=cn^2-\beta n+\kappa\log_2 n+O(1),\qquad
\kappa=\frac23\int_0^\infty\rho(x)^2\,dx>0.}$$

Here rho is the density of Y=sum_(j>=0) Exp(2^j), with independent summands.
The constants c and beta are unchanged. Directed arithmetic gives

$$0.2030499036887428718403<\kappa<0.2030499036887428718404.$$

The coefficient also simplifies to a [single q-product](kappa-product.md):
kappa=(q;q^2)_infinity/[3(q^2;q^2)_infinity], q=1/2. The older
density certificate above remains an independent check.

Thus the remainder after the quadratic and linear terms diverges. This note
proves a bounded residual after also subtracting the logarithm. Convergence
of that residual to a constant C is proved separately in the
[constant-term note](mean-constant-conjecture.md) (author proof, unreviewed),
by dominated convergence on the pieces of sections 2-4 below; the value
C~-0.1444306965 there is numerical, not certified.
For arbitrary fixed bounded height weights, the same estimates improve the
mean remainder from O(B h^2) to O(B h). A single logarithmic coefficient is
not asserted for every array, whose weights need not stabilize with height.

## 1. Reduce the problem to the diagonal cutoff error

Put a_r=2^(r+1), lambda_r=a_r-1, and

$$\delta_K=c-c_{K,K},\qquad
\sigma_K^2=\sum_{j>K}\lambda_j^{-2}
=\frac1{3a_K^2}+O(a_K^{-3}).$$

We will show

$$\delta_K=\frac{K}{12}\,4^{-K}\int\rho^2+O(4^{-K}). \tag{1}$$

The exact mean identity already proved gives

$$E I_h=cn^2-\beta n-(\beta+c)+
2^{h+2}\sum_{K\ge h}2^K\delta_K.$$

Using sum_(K>=h) K 2^(-K)=2^(1-h)(h+1), (1) makes the last term
kappa(h+1)+O(1). Since h+1=log_2(n+1)=log_2 n+o(1), the theorem follows.

## 2. Density bounds uniform in endpoint heights and cutoffs

Let D_(rs)^(K)=S_r^(K)-(S_s^(K))', with density f_(rs,K). For r>s and K>=r,

$$\|f'_{rs,K}\|_\infty\le4a_s^2,
\qquad \|f''_{rs,K}\|_\infty\le32a_s^3. \tag{2}$$

The second derivative may be understood almost everywhere; the first is
 globally Lipschitz. For the first bound, the negative path contains at least
two exponentials. Differentiate the first exponential density as a signed
measure, whose total variation is at most 2lambda_s, then convolve with the
second density, whose sup norm is lambda_(s+1), and the remaining laws.
For the second bound, if K-s>=2, differentiate each of the first two
exponential densities and convolve with the third. The bound is
4lambda_s lambda_(s+1) lambda_(s+2)<=32a_s^3.

The only exception is K=r=s+1. Start from Exp(lambda_r)-Exp(lambda_s).
Its distributional second derivative has a continuous part bounded by
lambda_r^2 lambda_s and an atom of absolute mass lambda_r lambda_s at zero.
Convolving with the remaining -Exp(lambda_r) gives a bound
2lambda_r^2 lambda_s<=8a_s^3. This also proves (2) in the exception.
The same bounds hold for infinite paths by convolution.

The omitted rows in c are O(4^(-K)), without a factor K. Indeed the first two
summands of S_s imply P(S_s<t)<=a_s^2 t^2. Uniformly E[S_r^2]<=C/a_r^2, so
P(S_s'<S_r)<=C(a_s/a_r)^2. Multiplication by p_r p_s=1/(a_r a_s)
and summation over s<r bounds row r by C/a_r^2.

## 3. A second-order smoothing expansion with summable error

The omitted path difference Z=U-U' is independent of D_(rs)^(K), centered,
with E Z^2=2sigma_K^2 and E|Z|^3<=C/a_K^3. The latter follows from the
exponential-sum third moment and E U=O(1/a_K). Taylor expansion of the CDF,
using (2), gives

$$p_{rs}-p_{rs}^{(K)}
=-\sigma_K^2 f'_{rs,K}(0)+O(a_s^3/a_K^3).$$

The infinite difference density satisfies
f'_(rs)(0)=E f'_(rs,K)(-Z), and (2) bounds its difference from f'_(rs,K)(0)
by C a_s^3/a_K. Thus we may replace the finite derivative by the infinite one
with the same error. Since

$$\sum_{r=1}^K\sum_{s<r}p_rp_s a_s^3
=\sum_{r=1}^K\frac1{a_r}\sum_{s<r}a_s^2\le C a_K,$$

the total weighted Taylor error is O(a_K^(-2)). Including omitted rows gives

$$\delta_K=\sigma_K^2\sum_{r=1}^K J_r+O(a_K^{-2}),\qquad
J_r=-\sum_{s<r}p_rp_s f'_{rs}(0). \tag{3}$$

The bound |p_rp_s f'_(rs)(0)|<=4a_s/a_r=4*2^(s-r) proves
|J_r|<=4. It also proves |delta_K(w)|<=C B(K+1)4^(-K) for arbitrary bounded
weights, hence their O(Bh) mean remainder.

## 4. The row derivative sum has a summable scaling error

Let rho_epsilon be the density of

$$Y_\epsilon=\sum_{j\ge0}\operatorname{Exp}(2^j-\epsilon),
\qquad 0\le\epsilon\le\tfrac12.$$

In particular rho=rho_0 and a_r S_r has density rho_(1/a_r). Uniformly on
this parameter interval,

$$\|\rho_\epsilon-\rho_0\|_1\le C\epsilon,
\qquad\|\rho'_\epsilon-\rho'_0\|_\infty\le C\epsilon,
\qquad\sup_\epsilon\|\rho'_\epsilon\|_\infty<\infty. \tag{4}$$

Here is a justification of the uniform parameter estimate. Separate the first
three exponential summands, with density u_epsilon, from the tail V_epsilon.
Their rates stay in compact subsets of (0,infinity). Differentiating their
explicit densities and convolutions shows uniformly bounded parameter
derivatives in L1 for u_epsilon and in sup norm for u'_epsilon; u''_epsilon
is also uniformly bounded. Couple tail summands as E_j/(2^j-epsilon), with
E_j iid Exp(1). Then
E|V_epsilon-V_0|<=epsilon sum_(j>=3)[2^j(2^j-1/2)]^(-1)<=C epsilon.
Translation in L1 costs ||u'_0||_1 times the shift, and translation of u'_0
in sup norm costs ||u''_0||_infinity times the shift. Convolve and average to
obtain (4). The same density bounds give the third assertion directly.

Integration by parts in f'_(rs)(0), followed by x=a_r t, gives

$$J_r=\sum_{d=1}^r2^{-d}\int_0^\infty
\rho_{1/a_r}(x)\rho'_{1/a_{r-d}}(2^{-d}x)\,dx.$$

Replacing both densities by their epsilon=0 limits costs at most
C(r+1)2^(-r): each retained d contributes at most
C2^(-d)(a_r^(-1)+a_(r-d)^(-1)), and omitted d>r have a geometric bound.
Consequently

$$J_r=J_\infty+O((r+1)2^{-r}),\quad
J_\infty=\sum_{d\ge1}2^{-d}\int\rho(x)\rho'(2^{-d}x)\,dx. \tag{5}$$

This error is summable over r. All integrals and series above are absolutely
controlled by (4) and the geometric weights.

## 5. The limiting derivative sum telescopes

The distributional identity Y=Exp(1)+Y'/2 gives

$$\rho'(x)=2\rho(2x)-\rho(x).$$

Set I_d=integral rho(x) rho(2^(-d)x) dx. Integration by parts, with zero
boundary terms, gives

$$2^{-d}\int\rho(x)\rho'(2^{-d}x)\,dx=I_d-I_{d+1}.$$

Because rho(0)=0 and rho is bounded, I_d->0 by dominated convergence.
Also integral rho'(x)rho(x)dx=0 and the same differential identity imply
I_0=I_1. Hence (5) telescopes to J_infinity=I_1=integral rho^2.
Substitution in (3), using sum_(r<=K)J_r=K integral rho^2+O(1), proves (1).

## 6. Certification and finite checks

For Y_N=sum_(j=0)^N Exp(2^j), partial fractions give
rho_N(t)=sum_j b_j exp(-2^j t), with

$$b_j=2^j\prod_{\substack{0\le k\le N\\k\ne j}}
\frac{2^k}{2^k-2^j},\qquad
\int\rho_N^2=\sum_{j,k}\frac{b_jb_k}{2^j+2^k}.$$

For N>=1, the first-two-phase density 2(e^(-t)-e^(-2t)), extended by zero,
is globally 2-Lipschitz. Convolution preserves that bound. The omitted tail
has mean 2^(-N), so ||rho-rho_N||_infinity<=2*2^(-N). Since both integrate
to one, |integral rho^2-integral rho_N^2|<=4*2^(-N). Therefore the kappa
truncation error is at most (8/3)2^(-N). Signed outward arithmetic with N=80
and 256 bits gives the displayed certificate.

`logarithmic_mean.py` checks the integrated-square formula against the separate
Laplace identity E[rho_N(Y_N)] in exact rational arithmetic and tests interval
containment. It also records exact means through 32,767 nodes and successive
remainders using certified c,beta intervals. The exact four-height combination
(mu_(h+3)-7mu_(h+2)+14mu_(h+1)-8mu_h)/3 annihilates the quadratic, linear,
and constant terms and returns kappa for an exact linear-in-h remainder.
It provides an additional diagnostic without any c or beta numerical input.
Finite increments approach kappa;
the asymptotic claim rests on the proof above, not on that observation.

```sh
python3 -m inversions.logarithmic_mean --verify --finite > inversions/results/logarithmic-mean.json
```
