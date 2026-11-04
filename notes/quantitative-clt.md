# A quantitative, nonoptimal Gaussian approximation

For each fixed nonzero bounded real array w, the existing block proof gives

$$\boxed{d_{\rm Kol}\left(
\frac{I_h(w)-c(w)n^2}{n^{3/2}},N(0,v(w))\right)
=O_w\left(n^{-1/9}(\log n)^{4/9}\right).}$$

The constants and the threshold in n depend on w. This is not uniform over
all nonzero arrays with a given sup norm, and is not claimed to be sharp.
The exact expectation may replace c(w)n^2 with the same bound. In particular,
the earlier statement that no quantitative rate was available was too weak.
An n^(-1/2) rate, suggested by finite skewness data, is not proved by this argument.

## Keep the block dependence explicit

Use the notation of the block theorem, with d=2^(K+1), M=2^(h-K), n=dM-1.
For fixed w!=0, strict positivity gives v_K>=v_*>0 once K>=K_0(w).
The leading sum is

$$L_{h,K}=\frac{Md}{n^{3/2}}\sum_{i=1}^M(W_K(Z_i)-E W_K).$$

Its variance is ((n+1)/n)^3 v_K. Since |W_K-EW_K|<=2Bd and Var W_K=d v_K,
the ordinary iid Berry-Esseen inequality gives Kolmogorov distance
O_w(d/sqrt(n)) from the Gaussian with that variance. Explicitly, the
standardized third absolute moment is at most 2B sqrt(d)/sqrt(v_K), and
M iid terms divide the bound by sqrt(M).

The conditional upper-clock residual satisfies

$$n^{-3}E[(I_h-J_{h,K})^2]\le C B^2(K+1)^2/d.$$

The centered deterministic block approximation error is at most
18B d(h+1)/sqrt(n) after normalization: lambda_(K+1)=2d-1 in the existing
explicit bound. The other terms in the Hoeffding decomposition are the
degenerate pair sum and the missing first-projection sum. As |H_K|<=Bd^2,
the canonical pair kernel is bounded by 6Bd^2. Degenerate kernels from
distinct pairs are uncorrelated, giving variance O(B^2 M^2 d^4). The missing
first-projection sum has variance O(B^2 M d^4). After dividing by n^3, their
combined squared L2 norm is O(B^2 d^2/n). All constants in these estimates
are independent of K,h; only B and the eventual lower bound v_* enter.

Thus the normalized statistic equals L_(h,K) plus a deterministic-in-size
error bounded by O(Bd(h+1)/sqrt(n)) and a random error E_(h,K) with

$$E[E_{h,K}^2]\le C B^2\left((K+1)^2/d+d^2/n\right).$$

No independence between this error and the leading sum is needed.

## Smooth and choose K

For a random error E of squared L2 norm at most r^2 and a Gaussian G whose
density is bounded, the elementary CDF sandwich gives

$$d_{\rm Kol}(X+E,G)\le d_{\rm Kol}(X,G)+r^2/\eta^2+C_w\eta.$$

Choose eta proportional to r^(2/3). The geometric variance-tail bound and
v_K>=v_* show that replacing N(0,((n+1)/n)^3 v_K) by N(0,v) costs
O_w(d^(-2)+n^(-1)). Altogether,

$$d_{\rm Kol}\le C_w\left[
\frac{d(h+1)}{\sqrt n}
+\left(\frac{(K+1)^2}{d}+\frac{d^2}{n}\right)^{1/3}
+d^{-2}+n^{-1}\right].$$

Choose a dyadic d within a factor two of n^(1/3)(h+1)^(2/3).
Then K=O(h), and the cubed-root term is O(n^(-1/9)(h+1)^(4/9)).
The first term n^(-1/6)(h+1)^(5/3) is smaller asymptotically, as are the
remaining terms. This proves the stated rate. Finally E[I_h(w)]-c(w)n^2=O_w(n),
so changing the centering adds O_w(n^(-1/2)) in Kolmogorov distance.

This is a coarse corollary of the block proof and the classical iid theorem,
not a claim of a new Berry-Esseen method. The exponent loss comes mainly from
L2 error transfer and the upper-clock estimate, not from a measured departure
from Gaussian behavior.

Classical attribution: A. C. Berry, *The accuracy of the Gaussian approximation
to the sum of independent variates*, Trans. Amer. Math. Soc. 49 (1941), 122-136,
[doi:10.1090/S0002-9947-1941-0003498-3](https://doi.org/10.1090/S0002-9947-1941-0003498-3);
C.-G. Esseen, *Fourier analysis of distribution functions*, Acta Math. 77 (1945),
1-125. No numerical universal Berry-Esseen constant is needed here.
