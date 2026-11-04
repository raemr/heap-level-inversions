# Audit of the block approximation

This is a follow-up check of the argument in `variance-limit.md`, performed
within this project. It does not replace independent mathematical review.
No defect was found in the conditional approximation or limit interchange.
The following details make the dependencies and error scale explicit.

## Uniform approximation constant

Retain the notation K, h, M, n of the block note. Let
m=2^{K+1}-1 and lambda=2^{K+2}-1. In its equation (3), one may use

$$|J_{h,K}-C_{h,K}-Q_{h,K}|
\le n\bigl((4\lambda+1)h+2^{K+1}\bigr).$$

Choose C_{h,K} as the expected contribution of pairs whose endpoints are both
above the blocks. Their completion times involve no retained bottom clocks,
so this is indeed a constant after conditioning.

For every remaining incomparable pair with LCA height ell, the finite and
infinite upper paths can be coupled with independent extra tails. When a
finite upper clock is present, their difference has density at most lambda,
uniformly over the retained bottom clocks. The combined extra-tail expectation
is at most 2^{2-ell}, giving error at most 4*lambda*2^{-ell}.
Two sibling blocks have ell=K+1 and no finite upper clocks; use the trivial
bound one, which is also at most 4*lambda*2^{-ell}.

There are at most 2^{h+ell} relevant pairs at LCA height ell. Summing gives
at most 4*lambda*h*2^h <=4*lambda*h*n. The within-block contribution is at
most M*m^2 <=mn. Incorrectly included ancestor/low pairs number at most nh,
and the fictitious outside heights above h have total weight at most M*m<=n.
Combining these gives the displayed bound, uniform in every bottom-clock value.

## Independence and normalization checks

- The density argument is applied after cancelling the common path through the
  LCA. The remaining upper paths are disjoint and independent. For a low/upper
  incomparable pair, the low path always contains the required height K+1
  clock. Ancestors are handled separately, not assigned an independence claim.
- Efron-Stein is applied conditionally only to the omitted clocks. Its result
  is then averaged before applying the unconditional squared-resampling bound.
  No conditional density estimate from the earlier proof is asserted after
  freezing the low clocks.
- The low blocks are iid for each fixed h,K. The approximation error divided
  by n^{3/2} tends to zero for fixed K; no uniform claim for K growing with h
  is needed. Only after h tends to infinity is K allowed to tend to infinity.
- For a fixed h, the sigma-fields of clocks of heights <=K are nested, even
  though the grouping into blocks changes. Their conditional variances increase.
- The first-projection identity contains the upper-vertex unary term B_K.
  Omitting it would give the wrong variance coefficient, including at K=0.
- The leading sum is M*d*sum_i(center(W_K(Z_i))), with n=dM-1 and d=2^{K+1}.
  Dividing its variance by n^3 gives Var(W_K)/d, precisely v_K.
- Degenerate kernels for pairs sharing one block are uncorrelated by conditioning
  on that block. This gives O_K(M^2) remainder variance. Disjoint pairs are
  independent. No full independence of all pair kernels is claimed.

## New consequences and unresolved questions

The mean correction now justifies centering the CLT at cn^2. The variance
coefficient now has an interval certificate based on a different finite-block
moment recurrence. The positive-increment argument now also gives a 4^{-K} block-tail bound.
These strengthen the result without changing the block
approximation's proof. Still unresolved: a finite-n expansion of the variance,
a rate of Gaussian approximation, and extensions to incomplete tree shapes.
