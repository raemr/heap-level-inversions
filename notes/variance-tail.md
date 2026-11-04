# A geometric bound for the variance-series tail

The positive block-increment representation gives a sharper remainder:

$$\boxed{0\le v-v_K\le\frac{28232}{3}\,4^{-K}.}$$

The constant is loose, but the exponential scale improves from K^2*2^{-K}
to 4^{-K}. The scripts use the minimum of this and the earlier bound.
This concerns the block approximation v_K. It does not establish an O(1/n)
correction to Var(I_h)/n^3, which is a different sequence.

## 1. A uniform bound on the profile derivative

Let rho_s denote the density of S_s and p_s=2^{-s-1}. We first show

$$\sup_{t>0}\sum_{s\ge0}p_s\rho_s(t)\le12=:C.$$

Convolving the first two exponentials bounds rho_s(t) by
lambda_s*lambda_{s+1}*t. Alternatively, separate the first exponential and
use the moment generating function of the rest to obtain

$$\rho_s(t)\le\lambda_s e^{-\lambda_s t}
\prod_{j>s}\frac{\lambda_j}{\lambda_j-\lambda_s}
=A_{s,s}\lambda_s e^{-\lambda_s t}\le4\lambda_s e^{-\lambda_s t}.$$

Indeed, A_{s,s}=1/product_{j=1}^{s+1}(1-2^{-j})<4. For an elementary bound,
the infinite product is at least
(1-1/2)(1-1/4)(1-1/8)*(1-sum_{j>=4}2^{-j})=147/512>1/4.
It follows that

$$p_s\rho_s(t)\le4\min(2^s t,e^{-2^s t}).$$

Split at the first index with 2^s*t>=1. The smaller arguments contribute
less than 8 by geometric summation. The larger ones contribute at most 4,
using e^{-2^j}<=2^{-j-1}. This proves the claim, also when the first group
is empty. Consequently every f_r from the block note is C-Lipschitz and
|f'_r(t)|<=C almost everywhere. Averaging over the positive shift A_K gives
|g'_{K,r}(t)|<=C. Local differentiation and integration are justified by this
bound; no uniform bound on f''_r is needed.

## 2. The derivative sum has variance O(2^K)

Write d=2^{K+1}, and define

$$D_K=\sum_{u\in T_K}g'_{K,r(u)}(P_u).$$

For a bounded function |q|<=C, the shifted exponential average
b(x)=E[q(x+Exp(lambda))] is 2C*lambda-Lipschitz. For example, differentiating
its integral gives b'=lambda*(b-q) almost everywhere. Further independent
averaging preserves the bound.

Consider two incomparable endpoints of heights r,s with LCA height ell.
Their common clock sum U has
Var(U)<=sum_{j>=ell}lambda_j^{-2}<=(4/3)*4^{-ell}.
Conditional on U, their private paths are independent and contain endpoint
clocks of rates lambda_r,lambda_s. Thus the conditional means of their
derivative contributions are Lipschitz with constants 2C*lambda_r and
2C*lambda_s. The independent-copy covariance identity gives

$$|\operatorname{Cov}(g'_{K,r}(P_u),g'_{K,s}(P_v))|
\le\frac{16}{3}C^2\lambda_r\lambda_s4^{-\ell}.$$

There are 2^{K+ell-r-s-1} ordered pairs of each such type. Using
lambda_r*lambda_s<=2^{r+s+2}, summing r,s<ell and then ell, their total
absolute covariance is at most

$$\frac{32}{3}C^2 2^K\sum_{\ell\ge1}\ell^2 2^{-\ell}
=32 C^2d.$$

For an ancestor endpoint of height r and descendant of height s<r, the
ancestor contribution has standard deviation at most C. The conditional mean
of the descendant contribution, given the ancestor's whole path U, is
2C*lambda_s-Lipschitz. Since sqrt(Var(U))<=2*2^{-r}, Cauchy-Schwarz gives
absolute covariance at most 4C^2*lambda_s*2^{-r}<=8C^2*2^{s-r}.
There are 2*2^{K-s} such ordered pairs. Their sum is at most

$$16C^2 2^K\sum_{r\ge1}r2^{-r}=16C^2d.$$

Diagonal terms total at most C^2d. Together,

$$\operatorname{Var}(D_K)\le49C^2d.$$

## 3. Cancellation controls the mean derivative

Each complete shifted marginal has law S_r, so

$$E D_K=d\sum_{r\le K}p_r\left(
\sum_{s<r}p_s\int\rho_r\rho_s-
\sum_{s>r}p_s\int\rho_r\rho_s\right).$$

Terms with r,s<=K cancel in pairs. The remaining terms have s>K, and
integral rho_r*rho_s<=lambda_r. Since p_r*lambda_r<=1 and
sum_{s>K}p_s=1/d, we get |E D_K|<=K+1. Thus

$$E[D_K^2]\le49C^2d+(K+1)^2\le(49C^2+2)d=7058d.$$

The last inequality uses (K+1)^2<=2*2^{K+1}. This cancellation is essential:
the deterministic bound |D_K|<=C*d alone would only give the earlier scale.

## 4. Apply the increment identity

For a bounded absolutely continuous function F and X~Exp(lambda), integration
by parts and Cauchy-Schwarz give

$$\operatorname{Var}(F(X))\le E[(F(X)-F(0))^2]
\le\frac4{\lambda^2}E[F'(X)^2].$$

To see the second step, put G=F-F(0). The boundary terms vanish and
integral G^2*lambda*exp(-lambda*x)=2*integral G*G'*exp(-lambda*x); apply
Cauchy-Schwarz and rearrange. The block functions are bounded with bounded
derivatives, so the integrations are valid.

Conditional on the two height-(K-1) child blocks, vary the root clock in W_K.
Its derivative is D_K. Averaging the inequality above and using the positive
increment identity yields, for K>=1,

$$0\le v_K-v_{K-1}
=\frac1d E[\operatorname{Var}(W_K\mid\text{children})]
\le\frac4{d\lambda_K^2}E[D_K^2]
\le28232\,4^{-K}.$$

Summing the geometric series over indices greater than K proves the advertised
bound. This proof supplies a rigorous geometric tail; it does not claim that
the increments have an asymptotic constant times 4^{-K}.
