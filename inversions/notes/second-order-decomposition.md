# Isolating the second-order variance term

The proposed expansion

$$\operatorname{Var}(I_h)=vn^3-\gamma n^2+o(n^2)$$

is still unproved. This note gives an exact decomposition that removes the
already-controlled first projection from that question, and a new computation
that separates the two remaining terms. It is not another fit of Var(I)/n^3.

## Exact empirical-measure identity

Let E be the disjoint union of copies of (0,infinity), indexed by vertex height.
On E define the symmetric kernel

$$k((r,x),(s,y))=
\begin{cases}1\{x>y\},&r>s,\\1\{y>x\},&s>r,\\0,&r=s.\end{cases}$$

Let mu=sum_r p_r Law(r,S_r), with p_r=2^(-r-1). Then mu is a probability
measure, its kernel projection is f_r(t), and integral k dmu dmu=2c.
Put d=n+1. Introduce a **single common** independent A_h~S_(h+1) above the
finite tree and let

$$\mathcal M_h=\sum_{u\in T_h}\delta_{(r(u),A_h+P_u)},\qquad
Z_h=\mathcal M_h-d\mu.$$

The common shift cancels in every comparison. Diagonal and same-height
contributions are zero, and ancestor pairs also contribute zero because their
times are increasing. Therefore I_h=(1/2) integral k dM_h dM_h, exactly.
Expanding M_h=d mu+Z_h gives

$$I_h=d\sum_u f_{r(u)}(A_h+P_u)-d^2c
+\frac12\iint k\,dZ_h\,dZ_h.$$

Average only over A_h, conditional on the finite-tree clocks. Define

$$\mathcal R_h=E\left[\frac12\iint k\,dZ_h\,dZ_h
\;\middle|\;\text{finite-tree clocks}\right].$$

(The symbol is separate from the mean remainder R_h in the mean note.) Then

$$\boxed{I_h=dW_h-d^2c+\mathcal R_h,}$$
$$\boxed{\operatorname{Var}(I_h)=d^3v_h
+2d\operatorname{Cov}(W_h,\mathcal R_h)+\operatorname{Var}(\mathcal R_h).}$$

This expansion centers the measure at d mu, not its actual finite-height
expectation. In particular Z_h is not a centered random measure; no iid or
degeneracy claim is being made about its quadratic term.

## What remains to prove

Write

$$a_h=\operatorname{Cov}(W_h,\mathcal R_h)/d,\qquad
b_h=\operatorname{Var}(\mathcal R_h)/d^2,\qquad \rho_h=2a_h+b_h.$$

The geometric variance-series bound gives d^3(v-v_h)=O(d). Consequently

$$\frac{\operatorname{Var}(I_h)-vn^3}{n^2}
=3v+\frac{d^2}{n^2}\rho_h+o(1).$$

Thus the proposed expansion is **equivalent** to convergence of rho_h, with
limit -gamma-3v. Separately proving a_h->a and b_h->b is sufficient and gives

$$\gamma=-3v-2a-b.$$

This equivalence alone does not prove convergence. Its use is that it expresses
the unknown term through the quadratic empirical-measure residual, while the
linear projection has only O(n) error in the original variance. The next
analytic task is a covariance/summability argument for this residual. A
Cauchy-Schwarz estimate by itself loses the needed n^2 scale.

## Computing the mixed term by exponential tilting

For a vertex z and a>0, let P_z be its full root path. Multiplying the joint
clock density by exp(-a P_z) changes the rate of every clock on that path
from lambda_j to lambda_j+a. Its normalizing constant is

$$L_z(a)=\prod_{j=r(z)}^h\frac{\lambda_j}{\lambda_j+a}.$$

Writing E_(z,a) for this tilted law gives the exact identity

$$\operatorname{Cov}(e^{-aP_z},I_h)
=L_z(a)(E_{z,a}I_h-E I_h).$$

Under the tilted law the clocks are still independent. Each pair probability
is a positive race between two serial exponential paths after the LCA.
A tree automorphism makes the mixed expectation the same for every z of a
given height. Relative to one canonical z, pairs are aggregated by private
path heights and by which clocks lie on z's root path. Pairs with no changed
private clock cancel from the difference automatically.

Expand the finite-cutoff g_(h,r) as a sum of exponentials. Summing the identity
above gives Cov(I_h,W_(h,L)) without a four-path second-moment calculation.
The existing recursive method gives v_(h,L). Hence

$$a_h=\operatorname{Cov}(I_h,W_h)/d-dv_h,$$
$$b_h=\operatorname{Var}(I_h)/d^2+dv_h
-2\operatorname{Cov}(I_h,W_h)/d.$$

For certification, the uniform per-profile path error epsilon implies
||center(W_h-W_(h,L))||_2<=n epsilon. The cubic upper bound then gives

$$|\operatorname{Cov}(I_h,W_h)-\operatorname{Cov}(I_h,W_{h,L})|
\le4n^{5/2}\epsilon.$$

The implementation rounds sqrt(n) upward, performs all tilted races and
coefficient operations with outward dyadic intervals, and separately adds
this error and the established v_h path error. The exact finite variance is
read from the independently cross-checked results.

## Finite-height results

The following values are rounded displays of certified intervals, not limits.
Full outward endpoints are in `results/variance-residual.json`.

| n | a_h | b_h | rho_h=2a_h+b_h |
|---:|---:|---:|---:|
| 7 | -0.0147350450953 | 0.0160248525611 | -0.0134452376295 |
| 15 | -0.0227388217987 | 0.0256910606653 | -0.0197865829321 |
| 31 | -0.0290012263064 | 0.0333221025617 | -0.0246803500511 |
| 63 | -0.0331815026233 | 0.0384176997888 | -0.0279453054579 |
| 127 | -0.0357023041156 | 0.0414830400659 | -0.0299215681653 |
| 255 | -0.0371246917189 | 0.0432074753962 | -0.0310419080416 |
| 511 | -0.0378930092673 | 0.0441363725511 | -0.0316496459835 |

The two terms have opposing signs and are individually larger than their
combination. This explains why analyzing only the linear projection cannot
supply gamma. Their apparent convergence is a conjectural guide, not a proof.
No numerical limiting value of gamma is certified.

```sh
python3 -m inversions.variance_residual --verify --heights 2 3 4 5 6 7 8 > inversions/results/variance-residual.json
```

The independent small-case test computes tilted expectations by an entire
vertex-frontier process, rather than the aggregated pair races. At h=2,L=3,
both give Cov(I,W_(2,3))=11276715/244834304 exactly. The h=1 covariance is zero.

## Height-index computation of the mixed term

The [compressed two-path calculation](mixed-covariance-compression.md)
removes vertex-pair enumeration from the mixed covariance. Exact fraction
checks agree with the original algorithm, and interval reports now reach
h=32 (n=8,589,934,591) for a_h. This extends only the mixed term, not the
finite full variance or b_h, and does not prove a limiting value.
