# Limiting mean on perfect binary trees

Let T_h be the perfect binary tree of height h, with n_h=2^{h+1}-1 vertices.
Choose its distinct-label min-heap uniformly, and let I_h be its cross-level
inversion count as defined in the other note.

## Theorem

There is a positive constant c such that

$$\frac{\mathbb E I_h}{n_h^2}\longrightarrow c.$$

For independent exponential variables with rates lambda_k=2^{k+1}-1, write

$$S_r=\sum_{k=r}^{\infty}E_k,\qquad E_k\sim\operatorname{Exp}(\lambda_k).$$

The sums converge almost surely and in L1 because their expectations are
summable. In a probability comparing S_r and S_s below, use **independent copies**
of the whole sums. Then

$$\boxed{c=\sum_{r=1}^{\infty}\sum_{s=0}^{r-1}
2^{-r-s-2}\Pr(S_s'<S_r).}$$

The constant is numerically about 0.027545. The series, not the rounded decimal,
is the exact specification. This proves E[I_h]=Theta(n_h^2).

## 1. Uniform heaps from exponential clocks

The sequential generator below is the standard completion-count construction
specialized using Knuth's tree hook formula. It is not a new sampling rule.
For primary bibliographic attribution see Björner and Wachs, *q-Hook length
formulas for forests*, JCTA 52 (1989), 165-187,
[doi:10.1016/0097-3165(89)90028-9](https://doi.org/10.1016/0097-3165(89)90028-9).
The exponential clocks are its continuous-time realization.

Heap labelings correspond to linear extensions of the ancestor partial order:
assign the next smallest label to an available frontier root. If N vertices
remain, their induced poset is a forest of full remaining subtrees. Its extension
count is N!/product(t_v). Removing an available root v removes its hook t_v from
the denominator, so the fraction of completions beginning with v is t_v/N.

Assign every vertex an independent exponential waiting time of rate t_v, started
when its parent finishes. By the memoryless property, each next completion is
chosen with probability t_v/sum(frontier subtree sizes)=t_v/N. The resulting
order is therefore a uniform linear extension. Completion times along paths are
sums of these independent waiting times. Common path segments cancel when two
vertices are compared.

## 2. Pair probabilities

Let u have depth d, v depth e>d, and their lowest common ancestor depth a<d.
Put r=h-d, s=h-e, K=h-a-1. After their shared ancestor, their independent path
times have distributions

$$S_r^{(K)}=\sum_{k=r}^K\operatorname{Exp}(2^{k+1}-1),\qquad
{S_s^{(K)}}'=\sum_{k=s}^K\operatorname{Exp}(2^{k+1}-1).$$

Define p_rs^(K)=Pr((S_s^(K))'<S_r^(K)). The pair is an inversion exactly when
the deeper vertex finishes first. There are 2^{d+e-a-1} ordered pairs of these
depths and this LCA depth: choose the ancestor, the branch containing u, and a
vertex in each branch. Thus

$$\frac{\mathbb E I_h}{n_h^2}=
\frac{2^{2h}}{n_h^2}
\sum_{r=1}^{h-1}\sum_{s=0}^{r-1}2^{-r-s}
\sum_{a=0}^{h-r-1}2^{-a-1}p_{rs}^{(h-a-1)}.$$

Ancestor pairs contribute zero and same-depth pairs are excluded.

## 3. Passing to the limit

For fixed r,s,a, K=h-a-1 tends to infinity. Couple the finite sums to their
infinite versions using the same waiting times. They converge almost surely.
The difference of the independent infinite sums has a continuous distribution
(each sum contains an independent exponential term), so equality has probability
zero. Therefore p_rs^(K) tends to p_rs=Pr(S_s'<S_r).

The probabilities are bounded by 1. The weights 2^{-r-s}2^{-a-1} are summable
over r>s>=0 and a>=0. Extend invalid finite-h terms by zero and apply dominated
convergence to this countable sum. Since 2^{2h}/n_h^2 tends to 1/4 and
sum_a 2^{-a-1}=1, the displayed series for c follows.

Its terms are nonnegative, and p_10>0: S_0' has positive probability of being
less than a sufficiently large finite M, while independently S_1>M has positive
probability from its Exp(3) summand. Thus c>0. The sum is finite by the summable
weights (indeed c<=1/3), proving the theorem.

## 4. Explicit truncation bound

For 1<=R<=K, compute

$$c_{R,K}=\sum_{r=1}^R\sum_{s=0}^{r-1}2^{-r-s-2}p_{rs}^{(K)}.$$

The outer-tail estimate is

$$B_R=\frac{3R+4}{18\,4^R(1-2^{-R-2})},\qquad
\boxed{|c-c_{R,K}|\le B_R+2^{1-K}.}$$

Indeed, p_rs <= lambda_s E[S_r], and
E[S_r] <= 2^{-r}/(1-2^{-r-1}). Since lambda_s < 2^{s+1},
the entire r-th row is at most r 4^{-r}/(2(1-2^{-r-1})). Summing r>R
and using sum_{r>R}r4^{-r}=(3R+4)/(9*4^R) gives B_R.
This replaces the earlier, valid but loose bound 2^{-R-1}.
For retained terms write each
infinite sum as its finite part plus an independent tail U. Because

$$\mathbb E U=\sum_{k>K}(2^{k+1}-1)^{-1}\le2^{-K},$$

the expected absolute difference of the two tails is at most 2^{1-K}. The
density of S_r^(K)-(S_s^(K))' is bounded by lambda_s: its convolution contains
an independent signed Exp(lambda_s) variable, whose density has that bound.
Conditioning on the independent tail difference therefore gives

$$|p_{rs}-p_{rs}^{(K)}|\le\lambda_s2^{1-K}.$$

Finally

$$\sum_{r=1}^R\sum_{s<r}2^{-r-s-2}\lambda_s
<\sum_{r\ge1}r2^{-r-1}=1.$$

This yields the stated bound. The subsequent [mean-correction argument](mean-correction.md)
uses the zero mean of the tail difference to improve the path term to
min(2^{1-K}, R(R+1)/(6*4^K)); the scripts use this sharper version.
These bounds control truncation, not floating-point error.
The `--exact` option uses rational arithmetic for finite exponential races and
therefore does provide a rigorous enclosure after adding this analytic bound.

## 5. How finite probabilities are computed

Compare the two paths using races between their current exponential phases.
At rates A and B, the first path advances with probability A/(A+B), and the
second with probability B/(A+B). The probability that the second finishes first
is the weighted sum of those two successor probabilities. Boundary values are
0 after the first finishes, and 1 after the second finishes. Dynamic programming
uses O(K^2) arithmetic operations per (r,s); all rates are integers, so exact
probabilities are rational.

The direct finite-tree pair calculation and the level-count distribution agree
on exact expectations in the tested cases. This numerical agreement supports
the implementation; the convergence proof above does not depend on it.
