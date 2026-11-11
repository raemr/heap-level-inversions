# Perfect b-ary trees and the large-branching limit

Fix an integer
b>=2 and take a perfect tree of height h, with n_h=(b^{h+1}-1)/(b-1).

## Exact recurrence

The binary level-count recurrence becomes

$$F(r+e_d;q)\mathrel{+}=(b r_{d-1}-r_d)
q^{\sum_{j>d}r_j}F(r;q).$$

Start at r=(1,0,...,0) and finish at (1,b,...,b^h). This directly computes
moments as well as the full generating polynomial. The number of heaps is
n!/product_v(t_v), the LOH count is product_{d=0}^h(b^d!), and the full rooted
shape-automorphism group has order (b!)^{(n-1)/b}. The action on distinct labels
is free and preserves I, just as in the binary case.

## Limiting mean

Set lambda_k=(b^{k+1}-1)/(b-1), and let
S_r=sum_{k=r}^infinity Exp(lambda_k), using independent copies when comparing
two such sums. Then

$$\frac{\mathbb E I_h}{n_h^2}\longrightarrow
c_b=\frac{(b-1)^2}{b^2}\sum_{r=1}^{\infty}\sum_{s=0}^{r-1}
b^{-r-s}\Pr(S_s'<S_r)>0.$$

Proof: the uniform-clock construction is valid for any rooted tree. The number
of endpoint pairs of depths d<e with LCA depth a<d is
(b-1)b^{d+e-a-1}. Substitute r=h-d and s=h-e in the pair expectation:

$$\frac{\mathbb E I_h}{n_h^2}=
\frac{b^{2h}}{n_h^2}\sum_{r=1}^{h-1}\sum_{s<r}b^{-r-s}
\sum_{a=0}^{h-r-1}(b-1)b^{-a-1}p_{rs}^{(h-a-1)}.$$

The inner geometric weights sum to 1 in the limit. The outer prefactor tends
to (b-1)^2/b^2. The dominated-convergence and positivity arguments from the
binary proof apply unchanged. This is a limit for each fixed b as h grows.

For the finite sum c_{b,R,K}, using r<=R and clocks only through K,

$$|c_b-c_{b,R,K}|\le b^{-R-1}
+\frac{2b^{-K}}{(b-1)^2},\qquad 1\le R\le K.$$

Indeed the omitted r terms have total weight at most b^{-R-1}.
Since lambda_k>=b^k, the expected tail beyond K is at most b^{-K}/(b-1).
The conditional density bound is lambda_s. The retained weighted sum of
lambda_s is at most

$$\frac{(b-1)^2}{b^2}\sum_{r\ge1}b^{-r}
\sum_{s<r}b^{-s}\frac{b^{s+1}}{b-1}
=\frac{b-1}{b}\sum_{r\ge1}r b^{-r}=\frac1{b-1}.$$

This proves the error bound. It excludes floating-point error unless the
finite sum is evaluated with exact fractions.

## Concentration also extends

In the resampling proof, replace the binary density sum by

$$\sum_{u\in T_z,v\in T_h}\min(t_u,t_v)
\le \frac{b^{k+h+1}}{b-1}\sum_{r,s\ge0}b^{-\max(r,s)}
=\frac{b^2(b+1)}{(b-1)^3}b^{k+h}\le12mn.$$

Here m is the subtree size at z, n is the whole tree size, and m>=b^k,
n>=b^h. The coefficient is at most 12 for b>=2. Also sum_z t_z<=n(h+1).
Thus Var(I_h)<=(13/2)n_h^3(h+1), and I_h/n_h^2 converges to c_b in L2,
in probability, and almost surely along heights under any coupling. This
assertion is for fixed b, not an unrestricted simultaneous limit in b and h.

## A second limit: c_b ~ 1/(2b^2)

After defining c_b by the h->infinity limit, let b tend to infinity. Then

$$\boxed{b^2 c_b\longrightarrow\tfrac12.}$$

Write p_rs=P(S_s'<S_r). Since S_s' contains an independent Exp(lambda_s),

$$p_{rs}\le\lambda_s\mathbb E S_r
\le\frac{b^{s+2-r}}{(b-1)^2}.$$

The contribution to c_b from all r>=2 is therefore bounded by

$$\frac{(b-1)^2}{b^2}\sum_{r\ge2}\sum_{s<r}
b^{-r-s}\frac{b^{s+2-r}}{(b-1)^2}
=\sum_{r\ge2}r b^{-2r}=O(b^{-4}).$$

Only (r,s)=(1,0) matters to leading order. Decompose S_0'=E_0'+S_1',
where E_0'~Exp(1). For independent copies of S_1,

$$p_{10}=\mathbb E[1-\exp(-(S_1-S_1')_+)].$$

Couple the first summand of bS_1 as b/(b+1) times a unit exponential.
The remaining tail has mean at most 1/(b-1) and second moment at most
2/(b-1)^2. Hence bS_1 converges in L2 to a unit exponential E. For independent
copies, Z_b=b(S_1-S_1')_+ converges in L2 to Z=(E-E')_+, and its second
moments are bounded. The inequality

$$0\le Z_b-b(1-e^{-Z_b/b})\le Z_b^2/(2b)$$

therefore yields b p_10 -> E[Z]=1/2. The (1,0) coefficient in c_b is
(b-1)^2/b^3, so b^2 c_b -> 1/2, as claimed.

The calculation formalizes the leading parent-level/leaf contribution. It is
an auxiliary asymptotic, not an algorithmic benefit for heap operations or X+Y.

## Reproduction

`python3 -m inversions.perfect_ary --verify` checks the generalized phase calculation
against the binary implementation, and checks finite means against a separate
integer DP for b=3,4,5. The DP is also checked against the hook-length total.
`results/branching-constants.json` records numerical constants and analytic
truncation bounds; its floating-point rounding is not certified.

## Sharper implemented truncation bound

With q=b^{-2}, the scripts now use

$$B_{b,R}=\frac{b-1}{b(1-b^{-R-2})}\,
\frac{q^{R+1}((R+1)-Rq)}{(1-q)^2},$$

$$|c_b-c_{b,R,K}|\le B_{b,R}+
\min\left(\frac{2b^{-K}}{(b-1)^2},
\frac{R(R+1)b^{-2K}}{2(b^2-1)}\right).$$

For the outer rows use p_rs<=lambda_s E[S_r],
E[S_r]<=b^{-r}/(1-b^{-r-1}) and lambda_s<=b^{s+1}/(b-1).
For the second path bound, the omitted tail difference is centered, its variance
is twice sum_{j>K}lambda_j^{-2}<=2*b^{-2K}/(b^2-1), and the density of the
finite difference is Lipschitz with constant lambda_r*lambda_s. The coefficient
of each retained pair times lambda_r*lambda_s is at most one. This is the same
argument as in [mean-correction.md](mean-correction.md). At b=2 both terms
reduce exactly to the binary implementation, including its rational error bound.
