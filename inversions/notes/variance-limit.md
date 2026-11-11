# Variance coefficient and Gaussian fluctuations

This extends the cubic bounds to a limit theorem for perfect binary trees.
The proof below is newly derived in this revision; the prior review of the
cubic bounds does not constitute review of this argument.

Let n=2^{h+1}-1 and let I_h count cross-level inversions in a uniform valid
distinct-label heap. Then

$$\frac{\operatorname{Var}(I_h)}{n^3}\longrightarrow v\in(0,16],
\qquad \frac{I_h-\mathbb E I_h}{n^{3/2}}
\ \xrightarrow{d}\ N(0,v).$$

The [mean correction](mean-correction.md) now proves E[I_h]-cn^2=O(n), so
cn^2 may replace the exact expectation in the CLT. The formula below
specifies v by a monotone sequence of finite-block variances with an explicit
remainder bound. It does not prove a finite-n expansion v-O(1/n).

## 1. Explicit specification of the coefficient

Write lambda_r=2^{r+1}-1, p_s=2^{-s-1}, and let F_s be the distribution
function of S_s=sum_{j=s}^infinity Exp(lambda_j). Every probability using two
paths uses independent copies. Define the bounded function

$$f_r(t)=\sum_{s<r}p_sF_s(t)+\sum_{s>r}p_s(1-F_s(t)).$$

In a height-K block, take independent vertex clocks X_u~Exp(lambda_{r(u)}),
where r(u)=K-depth(u) is height above the leaves. Let P_u be the sum of clocks
from the block root through u, including both endpoints. Independently let
A_K have the law S_{K+1}, and put

$$g_{K,r}(x)=\mathbb E[f_r(A_K+x)],\qquad
W_K=\sum_{u\in T_K}g_{K,r(u)}(P_u),\qquad
v_K=2^{-K-1}\operatorname{Var}(W_K).$$

The expectation over A_K is performed separately in each g; W_K is a function
only of the block clocks. The specification and error bound are

$$\boxed{v=\lim_{K\to\infty}v_K,\qquad
0\le v-v_K\le\min\left(2^{-K-1}(2K^2+9K+15),\frac{28232}{3}4^{-K}\right).}$$

The [recursive interval calculation](variance-certificate.md) uses the
[geometric tail bound](variance-tail.md) to certify
0.003348930699892714<v<0.003348930699892715.

## 2. Removing the upper clocks in conditional variance

Fix K<h. Partition the bottom K+1 levels into M=2^{h-K} disjoint height-K
blocks. Their clock vectors Z_1,...,Z_M are iid. Let B_{h,K} be the sigma-field
they generate and J_{h,K}=E[I_h|B_{h,K}]. Set d=2^{K+1}; then n=dM-1.

Apply Efron-Stein conditionally to just the clocks above these blocks, and
then average. The squared-resampling estimate from the sharp variance note is
E[(I-I^(z))^2] <= 2n^2(1+k+2k^2) for a vertex of height k. Therefore

$$\mathbb E[(I_h-J_{h,K})^2]
\le n^2 2^h\sum_{k>K}2^{-k}(1+k+2k^2). \tag{1}$$

The sum is 2^{-K}(2K^2+9K+15). Since 2^h/n tends to 1/2, this gives
the first bound in the boxed minimum. The sharper second bound is proved
separately using the positive increments.
Orthogonality also gives Var(I_h)=Var(J_{h,K})+E[(I_h-J_{h,K})^2].

## 3. Conditional expectation becomes a block U-statistic

For two blocks z,z', average their cross-block inversion count over independent
shifts A,A' with law S_{K+1}. Call the resulting symmetric bounded kernel
H_K(z,z'). It sums one inversion test for each pair of vertices at different
heights, oriented so that the shallower endpoint should finish first.

Upper vertices also matter. Define the bounded unary function

$$B_K(z)=\sum_{u\in T_K}\sum_{s>K}2^{K-s}
\Pr(A+P_u<S_s'),$$

where the shifts and outside paths are independent. Define

$$Q_{h,K}=\sum_{i<j}H_K(Z_i,Z_j)+M\sum_i B_K(Z_i). \tag{2}$$

We claim that for a deterministic constant C_{h,K},

$$|J_{h,K}-C_{h,K}-Q_{h,K}|\le C_K n(h+1). \tag{3}$$

Here C_K may depend on K but not h or the realized bottom clocks. The
[proof audit](block-proof-audit.md) supplies the explicit upper bound
n*((4*lambda_{K+1}+1)*h+2^{K+1}). The following
details are needed: an O(n^2) approximation would not suffice for the CLT.

* Comparisons between upper vertices have conditional expectation independent
  of the bottom clocks, and are absorbed in C_{h,K}.
* Comparisons inside one block have total at most M(d-1)^2=O_K(n).
* For two low endpoints in distinct blocks, let their LCA have height ell.
  Their common path cancels. Each remaining upper path runs from K+1 through
  ell-1. Replacing these by independent infinite paths adds independent tails
  whose combined mean is at most 2^{2-ell}. If ell>=K+2, the finite difference
  contains a signed Exp(lambda_{K+1}) variable, so its density is at most
  lambda_{K+1}, uniformly in the fixed lower-clock values. The change in the
  conditional comparison probability is at most C_K 2^{-ell}. If ell=K+1,
  bound the change by one and enlarge C_K.
* The same bound applies to a low endpoint and an incomparable upper endpoint
  of height s>K. Their LCA has ell>s, and the low path still includes the
  independent Exp(lambda_{K+1}) clock. The other finite path is s,...,ell-1.
* At LCA height ell, the number of endpoint pairs is at most a constant times
  2^{h+ell}. Thus summing the errors C_K 2^{-ell} over all LCA heights costs
  O_K(nh), uniformly in the bottom clocks.
* For the unary part, height s has 2^{h-s}=M*2^{K-s} upper vertices.
  Equation (2) includes ancestors of a low endpoint as though they were
  incomparable; at most nh such pairs must be removed. Extending s through
  infinity adds at most M^2(d-1) sum_{s>h}2^{K-s}=M(d-1)=O(n).

These observations prove (3). Centering doubles its bound at most; hence its
L2 norm divided by n^{3/2} tends to zero for fixed K.

## 4. First projection and fixed-block limit

For iid blocks Z,Z', write
h_1(Z)=E[H_K(Z,Z')|Z]-E[H_K(Z,Z')], and b(Z)=B_K(Z)-E[B_K(Z)].
The elementary order-two Hoeffding decomposition gives

$$Q_{h,K}-EQ_{h,K}=(M-1)\sum_i h_1(Z_i)+M\sum_i b(Z_i)+R_M,$$

where E[R_M^2]=O_K(M^2). To see the latter without invoking a theorem, subtract
the two first projections from each kernel. The resulting degenerate kernels
are uncorrelated for distinct index pairs, including pairs sharing one index,
by conditioning on that shared block. Their second moments are bounded.

For a block vertex u of height r, an outside endpoint of height s<=K has
multiplicity 2^{K-s}. Its shifted path law is exactly S_s. Adding the unary
upper-height terms gives

$$E[H_K(Z,Z')|Z]+B_K(Z)=d W_K(Z). \tag{4}$$

Therefore the leading centered sum is M*d*sum_i(W_K(Z_i)-EW_K), up to a sum
of M bounded terms. Since n/M tends to d, the ordinary iid CLT and the second
moment calculation yield, for fixed K,

$$\frac{\operatorname{Var}(J_{h,K})}{n^3}\to v_K,
\qquad\frac{J_{h,K}-EI_h}{n^{3/2}}\xrightarrow{d}N(0,v_K). \tag{5}$$

This is an application of classical U-statistic projection theory, not a new
probabilistic tool: Hoeffding, *A Class of Statistics with Asymptotically Normal
Distribution*, Ann. Math. Statist. 19 (1948), 293-325,
[doi:10.1214/aoms/1177730196](https://doi.org/10.1214/aoms/1177730196).
The decomposition and its variance estimate are supplied above explicitly.

## 5. Passing from blocks to the full heap

For fixed h the sigma-fields B_{h,K} increase with K. Consequently their
conditional-expectation variances increase. Taking h to infinity in (5)
shows v_K is nondecreasing. Also v_K<=16 by the cubic upper bound. Thus it
has a limit v, and (1), orthogonality, and (5) imply

$$v_K\le\liminf_h\frac{\operatorname{Var}(I_h)}{n^3}
\le\limsup_h\frac{\operatorname{Var}(I_h)}{n^3}
\le v_K+2^{-K-1}(2K^2+9K+15).$$

Let K tend to infinity. This proves both the variance limit and its error
bound. The earlier cubic lower bound makes v strictly positive.

For completeness, characteristic functions transfer the normal limit too.
For every real t, (1) and |exp(ix)-exp(iy)|<=|x-y| bound the limsup difference
between the characteristic functions of (I_h-EI_h)/n^{3/2} and its conditional
version by |t| times the square root of the remainder bound. First take h to
infinity using (5), then K to infinity. The limit is exp(-v*t^2/2).
No coupling between different heights is required.

There is also a positive increment representation. Conditional on the two
child blocks of T_K, averaging its root clock transforms every descendant g
into g_{K-1,r}; the root contribution becomes a constant. Thus

$$E[W_K\mid\text{two child blocks}]=W_{K-1}^{(1)}+W_{K-1}^{(2)}+\text{constant},$$

$$v_K-v_{K-1}=2^{-K-1}E[\operatorname{Var}(W_K\mid\text{child blocks})]\ge0.$$

Together with v_0 this is an explicit nonnegative series for v.

## 6. Evaluation and independent checks

The script `variance_limit.py` cuts every infinite path at L>K, expresses each
g as a finite sum of exponentials using the survival coefficients from the
mean note, and evaluates covariances by Laplace transforms. For endpoint
heights r,s and LCA height t in a height-K block,

$$E[e^{-aP_u-bP_v}]=
\prod_{j=t}^K\frac{\lambda_j}{\lambda_j+a+b}
\prod_{j=r}^{t-1}\frac{\lambda_j}{\lambda_j+a}
\prod_{j=s}^{t-1}\frac{\lambda_j}{\lambda_j+b}.$$

Ordered-pair multiplicities are 2^{K-r} on the diagonal r=s=t;
2^{K-min(r,s)} for ancestor pairs t=max(r,s), r!=s; and
2^{K+t-r-s-1} when t>max(r,s). Summing these covariances and dividing by
2^{K+1} gives v_{K,L}.

The uniform error in one g from cutting at L is at most
epsilon=(2*lambda_{K+1}+1/2)*2^{-L}. This follows from the same density-tail
coupling, using the Exp(lambda_{K+1}) summand in the finite shift, and the
omitted outside-height mass 2^{-L-1}. Thus

$$|v_{K,L}-v_K|\le8\sqrt{2^{K+1}}\,\epsilon+2^{K+1}\epsilon^2.$$

This uses ||center(W_K-W_{K,L})||_2 <= (2^{K+1}-1)*epsilon and sqrt(v_K)<=4.
The script reports this analytic error separately from v-v_K. Binary64
roundoff is not certified. Small instances are checked exactly against a
separate clock-forest race algorithm, and pair multiplicities are checked by
enumerating actual vertex pairs. None of these tests proves (3); that uniform
approximation is the central new step requiring independent mathematical review.


Selected deterministic evaluations (rounded, not certified):

| Block height K | v_K approximation |
|---:|---:|
| 0 | 0.000930048563 |
| 4 | 0.003250845712 |
| 8 | 0.003348361351 |
| 12 | 0.003348928341 |
| 16 | 0.003348930691 |
| 24 | 0.003348930700 |

The stable values are consistent with the subsequent interval certificate.
At K=24 the original remainder bound was about 4.12e-5; the new geometric
bound is about 3.34e-11. Stability alone does not certify digits; the
[certificate](variance-certificate.md) includes the proved remainder and rounding.

Reproduce the saved table and its exact checks:

```sh
python3 -m inversions.variance_limit --verify --heights 0 1 2 4 6 8 12 16 24 --cutoff 80
```
