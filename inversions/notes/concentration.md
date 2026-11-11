# Historical concentration proof: superseded bound

Update: [sharp-variance-order.md](sharp-variance-order.md) now removes the log
factor and proves a matching lower bound. The argument below is retained as
the first, weaker proof; the sharper note is the current result.

This extends the [limiting mean](limiting-mean.md) to the random variable itself. All labels are distinct and the distribution is uniform over
valid heaps on a fixed perfect binary tree.

## Result

Let n=2^{h+1}-1. Then

$$\operatorname{Var}(I_h)\le \frac{13}{2}n^2\bigl(h(n+1)+1-n\bigr)
\le \frac{13}{2}n^3(h+1).$$

Consequently

$$I_h/n^2\longrightarrow c\quad\text{in }L^2\text{ and in probability},$$

where c is the same series constant, approximately 0.027545, as in the mean
note. For every epsilon>0,

$$\Pr\{|I_h-\mathbb E I_h|\ge\epsilon n^2\}
\le \frac{13(h+1)}{2\epsilon^2n}.$$

These constants are deliberately loose. This is an O(n^3 log n) upper bound,
not a proof of Theta(n^3), a central limit theorem, or a variance constant.

## 1. Resample one clock

Use the independent clocks X_v~Exp(t_v) from the mean note, where t_v is the
size of the subtree at v. Vertex completion times are sums of clocks along
root-to-vertex paths. Replace X_z by an independent copy X_z', and write I^(z)
for the resulting inversion count. If z has subtree size m, every completion
time inside that subtree shifts by D=X_z'-X_z; all other times stay fixed.
The root clock changes no comparisons.

Let A_z count inversion indicators that change. Only pairs with exactly one
endpoint inside this subtree can change. Thus A_z<=mn and

$$|I-I^{(z)}|^2\le A_z^2\le mn A_z.$$

Comparable pairs always have inversion indicator zero. Same-depth pairs are
excluded from I. For bounding A_z we can overcount candidate pairs.

## 2. An anti-concentration bound for each pair

First separate pairs whose inside endpoint is z itself. There are at most n
of these, so their total contribution to E[A_z] is at most n. This separation
matters: X_z is being resampled, so it cannot simultaneously supply the
independent density bound used next.

For every remaining candidate pair, let u be a proper descendant of z and v
an incomparable vertex outside its subtree. Condition on X_z and X_z'. The
old completion-time difference, after cancelling the shared ancestor segment,
still contains the two independent endpoint clocks X_u and -X_v. Neither is
the resampled clock. Its conditional density is therefore bounded by
min(t_u,t_v): convolution cannot increase the supremum of a density, and
Exp(t) has density bounded by t.

A sign change requires this difference to lie in an interval of length |D|.
It follows that

$$\Pr\{\text{pair changes}\mid X_z,X_z'\}
\le \min(t_u,t_v)|D|.$$

For independent Exp(m) variables,

$$\mathbb E|D|=2/m-2\mathbb E\min(X_z,X_z')=1/m.$$

## 3. Sum the density bounds by subtree height

Suppose z has height k, so m=2^{k+1}-1. Inside its subtree there are 2^{k-r}
vertices of height r, and in the full tree there are 2^{h-s} vertices of height
s. Their rates are t_r=2^{r+1}-1. Including all pairs, even ones that cannot
contribute, gives

$$\begin{aligned}
\sum_{u\in T_z}\sum_{v\in T_h}\min(t_u,t_v)
&\le 2^{k+h+1}\sum_{r,s\ge0}2^{-\max(r,s)}\\
&=12\,2^{k+h}\le12mn.
\end{aligned}$$

Here sum_{r,s>=0}2^{-max(r,s)}=sum_{j>=0}(2j+1)2^{-j}=6.
Therefore E[A_z]<=n+(12mn)/m=13n, and

$$\mathbb E[(I-I^{(z)})^2]\le13mn^2.$$

## 4. Efron-Stein and convergence

The Efron-Stein inequality for independent coordinates gives (see
[Boucheron-Lugosi-Massart, Chapter 3](https://academic.oup.com/book/26549/chapter-abstract/195072371);
original source: [Efron-Stein, 1981](https://doi.org/10.1214/aos/1176345462))

$$\operatorname{Var}(I)\le\frac12\sum_{z\ne\mathrm{root}}
\mathbb E[(I-I^{(z)})^2]
\le\frac{13}{2}n^2\sum_{z\ne\mathrm{root}}t_z.$$

Double-count ancestor-descendant pairs including equal endpoints to obtain

$$\sum_z t_z=\sum_{d=0}^h(d+1)2^d=h(n+1)+1.$$

Removing the root contribution n proves the displayed variance bound. Apply
Chebyshev for the probability bound. Finally,

$$\mathbb E[(I_h/n^2-c)^2]
=\operatorname{Var}(I_h)/n^4+(\mathbb E[I_h]/n^2-c)^2\longrightarrow0.$$

The mean convergence is from the earlier note; no numerical fit is used here.
In fact, since sum_h (h+1)/(2^{h+1}-1)<infinity, Chebyshev and the first
Borel-Cantelli lemma also give almost-sure convergence along heights under
any common coupling of these uniform heap marginals. No independence between
different heights is needed. This does not assert a natural nested coupling.

## Verification and resolution

`python3 -m inversions.concentration --verify` checks the finite density-sum bound and
subtree-size identity over a range of heights, then reports exact finite
variances from the existing counting recurrence. These checks can detect
algebra or implementation errors; they do not replace review of the proof.
The gap in this original argument is closed by the joint-density estimate in
[sharp-variance-order.md](sharp-variance-order.md), which proves Theta(n^3).
