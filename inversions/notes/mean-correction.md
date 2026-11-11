# Mean error, linear correction, and CLT centering

The [sharper mean theorem](logarithmic-mean.md) adds
kappa*log_2(n)+O(1) to the quadratic and linear terms below. This note retains
the earlier explicit bounds used in the c and beta certificates.

For perfect binary trees n=2^{h+1}-1, the mean admits the refinement

$$\boxed{\mathbb E I_h=cn^2-\beta n+O(h^2),\qquad
\beta=2\sum_{K=0}^{\infty}2^K(c-c_{K,K}).}$$

Here c_{K,K} is the finite race approximation from the mean note, and c_{0,0}=0.
The series converges absolutely. A certified calculation gives

$$0.194728829890971617<\beta<0.194728831022249200.$$

In particular, E[I_h]-cn^2=O(n). Consequently the block CLT can be centered at
cn^2:

$$\frac{I_h-cn^2}{n^{3/2}}\xrightarrow{d}N(0,v).$$

These statements concern the mean correction. They do not establish a
second-order expansion of Var(I_h).

## 1. The omitted tails have zero mean difference

For r>s and K>=r, put D=S_r^(K)-(S_s^(K))', with independent paths.
The infinite difference is D+Z, where Z=U-U', independent of D, and U,U'
are iid copies of sum_{j>K}Exp(lambda_j). Thus EZ=0 and

$$EZ^2=2\sum_{j>K}\lambda_j^{-2}\le\frac23\,4^{-K}.$$

The density of Exp(a)-Exp(b) is

$$f(x)=\frac{ab}{a+b}
\begin{cases}e^{-ax},&x\ge0,\\e^{bx},&x<0.\end{cases}$$

It is continuous and globally Lipschitz with constant at most ab. Convolution
with a probability measure preserves this Lipschitz bound. Since the independent
endpoint clocks Exp(lambda_r) and -Exp(lambda_s) are summands of D, its density
has Lipschitz constant at most lambda_r*lambda_s. Its distribution function F
therefore satisfies

$$|F(x+z)-F(x)-f(x)z|\le\tfrac12\lambda_r\lambda_s z^2.$$

Average at x=0 over Z. The linear term vanishes, giving

$$\boxed{|p_{rs}-p_{rs}^{(K)}|
\le\lambda_r\lambda_s\sum_{j>K}\lambda_j^{-2}
\le\frac{\lambda_r\lambda_s}{3}\,4^{-K}.}$$

The same argument applies to two finite cutoffs, with the variance sum ending
at the larger cutoff. This is independently checked with exact race probabilities.

Because 2^{-r-s-2}*lambda_r*lambda_s<1, summing the retained rows gives the
improved error bound

$$|c-c_{R,K}|\le B_R+
\min\left(2^{1-K},\frac{R(R+1)}{6\,4^K}\right),$$

where B_R=(3R+4)/(18*4^R*(1-2^{-R-2})). Both the floating evaluation and the
directed-rounding certificate now use this bound.

## 2. Exact finite-height identity

Group inversion pairs by the height ell of their lowest common ancestor.
The two remaining paths have cutoff K=ell-1. For endpoint heights r>s,
there are 2^{h+ell-r-s-1} eligible pairs. Therefore

$$\boxed{\mathbb E I_h=2^{h+2}\sum_{K=0}^{h-1}2^K c_{K,K}.}$$

This identity is checked exactly against the independent finite-tree pair
calculation through height 8. Subtract c from each summand and use the geometric
sum to obtain

$$\mathbb E I_h=c(n+1)^2-(\beta+2c)(n+1)+R_h,$$

$$R_h=2^{h+2}\sum_{K=h}^{\infty}2^K(c-c_{K,K}).$$

For all K>=0, including c_{0,0}=0, the estimates above imply

$$|c-c_{K,K}|\le\frac{9K^2+21K+16}{54}\,4^{-K}.$$

For K=0 the bound follows directly from B_0, and for K>=1 it combines B_K
with the second-order path error. It follows that

$$\left|\beta-2\sum_{K=0}^{J}2^K(c-c_{K,K})\right|
\le\frac{9J^2+57J+112}{27\,2^J},$$

and, for h>=1,

$$\boxed{|R_h|\le\frac4{27}(9h^2+39h+64).}$$

Expanding n+1 gives E[I_h]=cn^2-beta*n-(beta+c)+R_h and the announced result.
The remainder bound is deliberately coarse. The subsequent
[logarithmic refinement](logarithmic-mean.md) proves R_h=kappa*h+O(1),
with kappa>0, so R_h has no finite limit. The residual after also subtracting
this logarithm is bounded; its convergence to a constant is not proved here.

## 3. A simple explicit O(n) bound

One can also bypass beta and bound the finite-height sum directly. Compare it
with c(n+1)^2. The omitted endpoint heights contribute at most 2(n+1), using
the original geometric outer-tail bound. The omitted LCA-depth weights cost
at most (8/3)(n+1): use p_rs<=lambda_s E[S_r],
E[S_r]<=(4/3)2^{-r} for r>=1, and sum_{r>=1}r2^{-r}=2.

For retained LCA height ell, the second-order probability bound costs at most
(2^{h-ell+2}/3)*ell*(ell-1). Summing uses
sum_{ell>=2}ell*(ell-1)2^{-ell}=4, giving another (8/3)(n+1).
Finally, c<=1/3 implies c*((n+1)^2-n^2)<=(2/3)(n+1). Altogether

$$|\mathbb E I_h-cn^2|\le8(n+1),\qquad h\ge1.$$

Dividing by n^{3/2} proves that replacing the exact mean by cn^2 does not
change the Gaussian limit. No numerical estimate of beta is needed for that
argument.

## 4. Certificate and reproduction

`mean_correction.py` encloses each c_{K,K} with the positive fixed-point race
recurrence, propagates intervals through the signed difference c-c_{K,K}, and
adds the explicit beta-series tail. All endpoints and error additions are
rational. The mean c is enclosed at higher precision before multiplying its
uncertainty by the geometric weights; a rounded decimal for c is insufficient.

```sh
python3 -m inversions.mean_correction --verify
```

Defaults J=40 and 192-bit rounding produce `results/mean-correction.json`.
The verification checks the finite-height identity, exact finite-cutoff
probability differences, and rounding intervals against exact fractions.
