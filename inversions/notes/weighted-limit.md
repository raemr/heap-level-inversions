# Bounded height weights and a joint Gaussian limit

The extension is for **fixed weights indexed by height above the leaves** on
perfect binary trees. It is not a theorem for arbitrary tree shapes, weights
that change with h, or unbounded depth penalties.

Let w=(w_rs : r>s>=0) be real with B=sup|w_rs|<infinity. Define

$$I_h(w)=\sum_{r(u)>r(v)}w_{r(u),r(v)}\,1\{A(u)>A(v)\},
\qquad r(u)=h-\operatorname{depth}(u),\quad n=2^{h+1}-1.$$

The uniform law is on valid distinct-label min-heaps. Negative weights are
allowed. Put lambda_r=2^{r+1}-1, p_r=2^{-r-1}, let S_r be the sum of independent
Exp(lambda_j) variables for j>=r, and write F_r for its CDF. Distinct paths in
probabilities below are independent unless sharing is stated explicitly.

## Theorem

There exist c(w), beta(w), and v(w)>=0 such that

$$E I_h(w)=c(w)n^2-\beta(w)n+O(B\log n),$$
$$\frac{\operatorname{Var}(I_h(w))}{n^3}\longrightarrow v(w),\qquad
\frac{I_h(w)-c(w)n^2}{n^{3/2}}\xrightarrow{d}N(0,v(w)).$$

Here N(0,0) denotes the point mass at zero. The mean coefficients are linear
in w; v is a nonnegative quadratic form. In particular,

$$c(w)=\sum_{r>s}p_rp_sw_{rs}\Pr(S_s'<S_r).$$

Define c_KK(w) by restricting r<=K and cutting both paths at K, with c_00=0.
Then

$$\beta(w)=2\sum_{K\ge0}2^K(c(w)-c_{KK}(w)).$$

For the variance, set

$$f_r^w(t)=\sum_{s<r}p_sw_{rs}F_s(t)
+\sum_{s>r}p_sw_{sr}(1-F_s(t)),$$
$$g_{K,r}^w(x)=E[f_r^w(A_K+x)],\qquad A_K\sim S_{K+1},$$
$$W_K(w)=\sum_{u\in T_K}g_{K,r(u)}^w(P_u),\qquad
v_K(w)=2^{-K-1}\operatorname{Var}(W_K(w)).$$

P_u is the path sum including the block root; the expectation over A_K is
inside each g. We have

$$0\le v_K(w)\uparrow v(w)\le16B^2,$$
$$0\le v(w)-v_K(w)\le B^2\min\left\{
2^{-K-1}(2K^2+9K+15),\frac{28232}{3}4^{-K}\right\}.$$

For every nonzero bounded real array, **v(w)>0**, including signed arrays.
The [Dirichlet-series argument](signed-positivity.md) proves this at the least
participating height. The zero array is the only zero-variance case.

For finitely many fixed bounded arrays w^(1),...,w^(m), the corresponding
centered, n^{-3/2}-scaled statistics converge jointly to a centered Gaussian
vector. Its covariance matrix is

$$\Sigma_{ij}=\frac12\{v(w^{(i)}+w^{(j)})-v(w^{(i)})-v(w^{(j)})\}.$$

The covariance matrix is nonsingular exactly when the arrays are linearly
independent. This statement does not assert a Gaussian process limit over all arrays.

## Proof, with the changes to the unweighted argument made explicit

**Mean.** The [logarithmic-mean estimate](logarithmic-mean.md) improves the
remainder below to O(Bh); the explicit older O(Bh^2) bound remains a valid
coarse bound for certificates. Group pairs by their LCA height exactly as in the mean note. The
multiplicity does not depend on weights, so

$$E I_h(w)=2^{h+2}\sum_{K=0}^{h-1}2^K c_{KK}(w).$$

Every absolute truncation estimate is multiplied by at most B. In particular,

$$|c(w)-c_{KK}(w)|\le B\frac{9K^2+21K+16}{54}\,4^{-K}.$$

Absolute summability gives the beta formula and
E I_h(w)=c(w)n^2-beta(w)n-(beta(w)+c(w))+R_h(w), where
|R_h(w)|<=4B(9h^2+39h+64)/27. The simpler bound
|E I_h(w)-c(w)n^2|<=8B(n+1) also follows by taking absolute values in the
original comparison proof. Thus replacing the mean by c(w)n^2 is legitimate.

**Resampling.** A resampled clock changes a set of pair indicators. If their
unweighted number is A_z, then |Delta I_h(w)|<=B A_z even for signed weights.
The joint-density estimate for E[A_z^2] is unchanged. Hence

$$E[(I_h(w)-I_h^{(z)}(w))^2]\le2B^2n^2(1+k+2k^2)$$

for a vertex of height k. Efron-Stein gives Var I_h(w)<=16B^2 n^3 and the
conditional residual estimate from the block proof with factor B^2.

**Block projection.** Multiply each pair test in H_K by its endpoint weight;
in the upper-vertex unary function use w_sr for the outside height s>K and
inside height r<=K. All four approximation errors in the unweighted proof
are bounded in absolute value by B times their former bound. Thus

$$|J_{h,K}(w)-C_{h,K}(w)-Q_{h,K}(w)|
\le Bn[(4\lambda_{K+1}+1)h+2^{K+1}].$$

This is o(n^{3/2}) for fixed K. The projection identity becomes

$$E[H_K^w(Z,Z')\mid Z]+B_K^w(Z)=2^{K+1}W_K(w).$$

The degenerate order-two remainder still has variance O_K(B^2 M^2).
The iid CLT, the conditional Efron-Stein sandwich, and characteristic-function
transfer therefore prove the asserted variance limit and scalar CLT, including
when the limiting variance vanishes.

**Positive increments and geometric tail.** Averaging the block root clock
still converts each descendant g_K into g_(K-1); the root term averages to a
constant. Thus v_K-v_(K-1)=2^{-K-1} E Var(W_K|children)>=0. The density bound
sum_s p_s rho_s<=12 gives |(f_r^w)'|<=12B. The derivative covariance argument
uses only this bound, giving Var D_K<=49(12B)^2 d for d=2^{K+1}.
In E D_K the (r,s) and (s,r) terms cancel with the **same** coefficient w_max,min;
the remaining heights s>K give |E D_K|<=B(K+1). Consequently
E D_K^2<=7058 B^2 d. Conditional exponential Poincare gives
v_K-v_(K-1)<=28232 B^2 4^{-K}; summing proves the geometric bound.

**Strict positivity.** At the least participating height s, only the root
contributes to W_s. Write its profile as an absolutely summable exponential
series. If r_0>s is the least index with w_(r_0,s)!=0, the coefficient of its
slowest exponential is L_(s+1)(lambda_(r_0)) p_(r_0) w_(r_0,s) A_(r_0,r_0),
which is nonzero. Faster exponentials cannot cancel that term. The profile
is therefore nonconstant on the exponential root clock's support. The full
summability and uniqueness proof is in [signed positivity](signed-positivity.md).

**Joint convergence.** For any fixed real vector a, sum_i a_i I_h(w^(i))
is I_h(sum_i a_i w^(i)), whose array remains bounded. Apply the scalar theorem
and Cramer-Wold. Taking variance limits of sums gives the stated covariance
matrix and proves the quadratic-form claim.

## Computation and what the extension adds

Examples isolate inversions across adjacent levels, inversions between heights
1 and 0, or give a geometrically decreasing penalty to larger height gaps.
Together they describe how cross-level disorder is distributed, rather than
only its total. This is a family of observables under the same heap law;
weights and U-statistic CLTs themselves are classical.

`weighted_inversions.py` compares exact frontier moments, independent joint
clock races, and exhaustive valid-label enumeration. It also compares the
weighted recursive Laplace calculation against the separate pair-type formula,
including a signed example and zero weights. Interval certificates use the same
outward arithmetic and the proved B^2-scaled path and block errors.

```sh
python3 -m inversions.weighted_inversions --verify --certify > inversions/results/weighted-inversions.json
```

The new theorem and its nondegeneracy argument need external review; the
checks test formulas and implementations, not the asymptotic proof.
