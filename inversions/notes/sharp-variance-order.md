# Sharp variance order on perfect binary trees

This strengthens the earlier concentration note.
For n=2^{h+1}-1 with h>=2 and a uniformly chosen distinct-label min-heap,

$$a n^3\le\operatorname{Var}(I_h)\le16n^3,
\qquad a=\frac{(1-e^{-1/12})e^{-8}}{8192}>0.$$

Thus Var(I_h)=Theta(n^3). These bounds alone do not give a variance limit or
a CLT. A subsequent [block approximation](variance-limit.md) supplies those
conclusions and an explicit coefficient formula.

## Upper bound: keep the second-moment structure

Use the independent clocks X_v~Exp(t_v). Resample X_z, where z roots a subtree
of size m and height k. All completion times in that subtree shift by
D=X_z'-X_z. We have E|D|=1/m and E[D^2]=2/m^2.

As before, only incomparable, different-depth pairs crossing the subtree
boundary can change inversion status. Separate those whose inside endpoint is
z itself; their count A_0 is at most n. For each proper descendant u of z,
let B_u be the number of changed eligible comparisons with outside vertices.
Put B=sum_u B_u. Then

$$|I-I^{(z)}|\le A_0+B,\qquad
\mathbb E[(I-I^{(z)})^2]\le2n^2+2\mathbb E[B^2].$$

For a fixed u, conditioning on X_z,X_z' leaves its endpoint clock independent.
The old time difference with an outside endpoint has density at most t_u.
Consequently E[B_u]<=nt_u/m. Since B_u<=n,

$$\mathbb E[B_u^2]\le n^2t_u/m.$$

For DISTINCT inside endpoints u,u', compare them with any eligible outside
endpoints v,v', which may coincide. Condition on X_z,X_z' and all clocks
except X_u,X_{u'}. The vector of old time differences
(T_u-T_v,T_{u'}-T_{v'}) is an affine transform of these two independent
exponentials, with coefficient matrix

$$\begin{pmatrix}1&\mathbf1_{u'\text{ ancestor of }u}\\
\mathbf1_{u\text{ ancestor of }u'}&1\end{pmatrix}.$$

Its determinant is one: distinct vertices cannot both be ancestors of each
other. Outside endpoint paths contain neither inside endpoint, since they
cannot descend from z. The joint density is bounded by t_u t_{u'}. Each sign
change requires one coordinate to lie in an interval of length |D|; the joint
event therefore has conditional probability at most t_u t_{u'} D^2. Summing
over at most n^2 outside pairs gives

$$\mathbb E[B_uB_{u'}]\le2n^2t_ut_{u'}/m^2.$$

Let S=sum_{u proper descendant of z}t_u. Counting ancestor-descendant pairs
within this height-k subtree gives S<=mk. Combining diagonal and off-diagonal
terms,

$$\mathbb E[B^2]\le n^2S/m+2n^2S^2/m^2
\le n^2(k+2k^2).$$

Efron-Stein now yields

$$\operatorname{Var}(I)\le n^2\sum_z(1+k_z+2k_z^2)
\le n^2 2^h\sum_{k\ge0}2^{-k}(1+k+2k^2)
=16\,2^h n^2\le16n^3.$$

The root contributes zero in reality; including its bound only weakens the
inequality. The infinite sum is 16 because the three geometric moments are
2, 2, and 6. The earlier log factor came from bounding A_z^2 by mn A_z,
which discarded the joint-event information used here.

## Lower bound: leaf-clock projections

For each leaf v, let g_v(x)=E[I | X_v=x], where X_v~Exp(1). Every inversion
involving this leaf compares it with a shallower incomparable vertex, so g_v
is nonincreasing. All other indicators are independent of X_v.

There are M=2^{h-1}-1 vertices u at depth h-1 other than the parent of v.
For each, cancel the common path of u and the parent of v. The remaining
times are independent identically distributed sums

$$S_1^{(K)}=\sum_{j=1}^K\operatorname{Exp}(2^{j+1}-1),\qquad K\ge1.$$

The inversion probability conditioned on X_v=x is P(W>x), where W is the
difference of these independent sums. W is continuous and symmetric, has
density bounded by 3, and E[S_1^{(K)}]<=sum_{j>=1}2^{-j}=1. Thus

$$\Pr(W>1/12)\ge\tfrac12-3/12=\tfrac14,
\qquad \Pr(W>8)\le\Pr(S_1^{(K)}>8)\le\tfrac18.$$

For x<=1/12 and y>=8, these M comparisons contribute at least M/8 to
g_v(x)-g_v(y). All other contributions are nonnegative by monotonicity.
For independent Exp(1) variables X,X', the variance identity gives

$$\operatorname{Var}(g_v(X))=\tfrac12\mathbb E[(g_v(X)-g_v(X'))^2]
\ge(1-e^{-1/12})e^{-8}(M/8)^2.$$

The centered first-coordinate projections
Y_v=E[I|X_v]-E[I] are pairwise orthogonal because the leaf clocks are
independent. Moreover E[(I-EI)Y_v]=E[Y_v^2]. Subtracting their sum and
expanding a nonnegative squared norm proves

$$\operatorname{Var}(I)\ge\sum_{v\text{ leaf}}\operatorname{Var}(g_v(X_v)).$$

There are 2^h>n/2 leaves, and M=(n-3)/4>=n/8 when n>=7. The advertised
lower bound follows. Its tiny constant is for a proof of order, not an
estimate of the actual variance coefficient.

## Consequences and checks

Chebyshev improves to P(|I-EI|>=epsilon n^2)<=16/(epsilon^2 n). Standard
deviation has order n^{3/2}; this fact alone does not imply normality.
The mean and branching-factor results remain unchanged. This note proves
the matching lower bound only for perfect binary trees.

`python3 -m inversions.sharp_variance --verify` checks the finite algebra and compares
the upper bound with all saved exact variances. It additionally integrates
the leaf projection for h=2 analytically: g_v(x)=(1/2)e^{-3x}, whose variance
is 9/448. The sum over four leaves is 9/112, below the full variance 9/20.

The leaf projection is not a sharp-constant calculation: at h=2 it accounts
for only (9/112)/(9/20)=5/28 of the full variance. Other projections matter.
