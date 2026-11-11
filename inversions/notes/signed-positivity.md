# Strict positivity for every nonzero bounded weight array

The variance quadratic form in the weighted limit theorem is **positive
definite**:

$$\boxed{v(w)>0\quad\Longleftrightarrow\quad w\ne0.}$$

This replaces the earlier restriction to nonnegative weights and its suggestion
that signed nonzero arrays might have zero variance.

Let s be the least height participating in any nonzero weight. At block height
K=s, all profiles for lower heights vanish, and only the root contributes:

$$W_s(w)=g_{s,s}^w(X_{\rm root}),\qquad
g_{s,s}^w(x)=\sum_{r>s}p_rw_{rs}E[1-F_r(A_s+x)].$$

Let r_0>s be the least index with w_(r_0,s)!=0. The infinite survival expansion
from the q-series note gives

$$g_{s,s}^w(x)=\sum_{k\ge r_0}b_k e^{-\lambda_k x},\qquad
b_k=L_{s+1}(\lambda_k)\sum_{r=s+1}^k p_rw_{rs}A_{r,k}.$$

Here L_(s+1) is the Laplace transform of A_s=S_(s+1). The coefficient bound
|A_(r,k)|<=C 2^(-(k-r)(k-r+1)/2) and boundedness of w imply
|b_k|<=C B 2^(-k). Thus this is an absolutely summable Dirichlet series,
including at x=0, and exchanging the sums and the shift expectation is valid.
Its first coefficient is

$$b_{r_0}=L_{s+1}(\lambda_{r_0})p_{r_0}w_{r_0,s}A_{r_0,r_0}\ne0.$$

The other factors are strictly positive. Consequently

$$e^{\lambda_{r_0}x}g_{s,s}^w(x)\longrightarrow b_{r_0}\ne0
\quad(x\to\infty).$$

For example, dominated convergence on the summable tail proves this directly.
Since g(x)->0 but g is not identically zero, it is a nonconstant continuous
function on the positive half-line. The root clock has a strictly positive
exponential density there. Hence Var(W_s(w))>0, and monotonicity of block
variances gives v(w)>=v_s(w)>0. The zero array trivially has zero variance.

For a finite family w^(1),...,w^(m), the limiting covariance matrix satisfies

$$a^T\Sigma a=v\left(\sum_i a_iw^{(i)}\right).$$

It is therefore nonsingular if and only if the weight arrays are linearly
independent (as arrays on all r>s>=0). This characterizes exactly when the
joint Gaussian law is nondegenerate; it does not require every weight to
have the same sign.
