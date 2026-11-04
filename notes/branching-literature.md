# Relation to bifurcating Markov chains and branching particle limits

The additive projection CLT can be placed inside an existing theorem, not
merely compared by analogy. This materially narrows the novelty claim:
Gaussianity of the additive part is covered by established BMC theory after
the embedding below. The pair-to-additive reduction, explicit coefficients,
logarithmic mean term, and positivity for every nonzero weight array remain
statistic-specific claims to assess.

## Sources and scope of the comparison

- Guyon (2007), [Limit theorems for bifurcating Markov chains](https://arxiv.org/pdf/0710.5434),
  Ann. Appl. Probab. 17, 1538-1569: Section 2.4, Theorem 19 and its corollaries
  were read. The basic CLT treats conditionally centered mother-daughter
  functionals through martingale increments.
- Bitseki Penda and Delmas, [pointwise ergodic conditions](https://arxiv.org/pdf/2012.04741),
  Assumptions 2.2, 2.4 and Theorem 3.1 were inspected directly. Their
  subcritical theorem allows different additive functions at different
  distances from the final generation. It is the relevant theorem below.
  Their [L2 version](https://arxiv.org/pdf/2106.07711) is another nearby approach;
  no application of its separate hypotheses is claimed here.
- Adamczak and Milos, [U-statistics of Ornstein-Uhlenbeck branching particle systems](https://arxiv.org/pdf/1111.4560),
  J. Theoret. Probab. 27 (2014), 1071-1111: the model and U-statistic setup in
  the introduction were inspected. Pair statistics on dependent branching
  populations and their projection limits are therefore not new in principle.
  Their continuous-time Gaussian-motion model is different from this heap law.
- Biggins (1990), [The central limit theorem for the supercritical branching random walk](https://doi.org/10.1016/0304-4149(90)90018-N),
  SPA 34, 255-274: publisher abstract inspected; full text unavailable.
  Its particle-position CLT includes generation-dependent environments.
  Height dependence alone is consequently not a valid reason to dismiss the
  branching-random-walk literature.

## An exact homogeneous state-space embedding

Write each heap clock as X_u=E_u/(2^(r(u)+1)-1), where the E_u are iid Exp(1).
On every vertex define a sequence Z(u)=(Z_m(u):m>=0) by

$$Z_m(u)=E_u+2^{-(m+1)}Z_m(\operatorname{parent}(u)),$$

starting from zero before the root. The state space can be the nonnegative
cone of the separable Banach space c of convergent real sequences, with sup
norm. The transition is homogeneous: z maps to Dz+E*1, where
D=diag(1/2,1/4,...), and the two child noises are independent.

Put a_r=2^(r+1), epsilon_r=1/a_r. Expanding a geometric series gives the exact
finite-path identity

$$a_r P_u=\sum_{m\ge0}\epsilon_r^m Z_m(u).$$

Indeed the ancestor j steps above contributes
E_ancestor/(2^j-epsilon_r) on both sides. All terms are nonnegative and the
series converges, so rearrangement is legitimate. Thus the unsmoothed
additive projection is

$$L_h(w)=\sum_{u\in T_h}q_{r(u)}^w(Z(u)),\qquad
q_r^w(z)=f_r^w\left(a_r^{-1}\sum_{m\ge0}\epsilon_r^m z_m\right).$$

The family q_r is bounded by B and uniformly 12B-Lipschitz, using the profile
derivative bound and a_r^(-1)/(1-epsilon_r)=1/(a_r-1)<=1.

## Checking the pointwise BMC assumptions

The lineage chain has stationary state
Z_m^*=sum_(j>=0)2^(-(m+1)j)E_(-j). Its sup norm is Z_0^*, which has all
moments, and Z_m^*->E_0, so this state belongs to c almost surely.
Under a common-noise coupling, two states contract in sup norm by 2^(-k)
after k steps.

Take F to be the vector space of functions with polynomial growth and a
polynomially bounded Lipschitz modulus: for some C,p,

$$|F(x)|\le C(1+\|x\|)^p,\quad
|F(x)-F(y)|\le C\|x-y\|(1+\|x\|+\|y\|)^p.$$

It contains constants, is closed under squares, and is integrable under the
initial Exp(1)*1 law and the stationary law. Conditional independence of the
children gives P(F tensor G)=QF*QG, which stays in the class by the same
coupling and exponential moment bounds. These verify structural Assumption 2.2.
Coupling a lineage started at x with a stationary one gives

$$|Q^kF(x)-\pi F|\le C_F 2^{-k}(1+\|x\|)^{p+1}.$$

The polynomial envelope is itself in F. This verifies Assumption 2.4 with
alpha=1/2<1/sqrt(2). For the bounded uniformly Lipschitz sequence q_r, a common
linear envelope C B(1+||x||) works, as required by equation (5) of that paper.
Thus Theorem 3.1 supplies a Gaussian limit for the additive sum over backward
heights. Its centering uses pi q_r. Replacing it by E L_h costs O(Bh), because
the contribution at depth j is bounded by 2^j times C B 2^(-j).
This is negligible relative to sqrt(n).

## What must still be proved for the heap pair statistic

The preceding theorem alone is not a theorem about I_h. Our block estimates
supply the necessary centered L2 linearization:

$$\|I_h-EI_h-(n+1)(L_h-E L_h)\|_2=o(n^{3/2}). \tag{1}$$

To see this independently of any CLT, first use W_h instead of L_h. Conditioning
W_h on bottom height-K blocks gives exactly sum_i W_K(Z_i) plus a constant:
each integrated upper path has law S_(K+1). Hence

$$\operatorname{Var}(W_h-E[W_h\mid\mathcal B_{h,K}])
=(n+1)(v_h-v_K).$$

The conditional upper-clock residual for I_h, the deterministic O_K(nh)
block approximation, and the degenerate-kernel O_K(n^2) variance estimate
show that the limsup of the normalized L2 error in (1), with W_h, is bounded
by a constant times

$$B(K+1)2^{-K/2}+\sqrt{v-v_K}.$$

Take h to infinity first and then K to infinity. Finally,
|W_h-L_h|<=12B n E[A_h]=O(B) uniformly in all finite clocks, because
E[A_h]=O(1/n). This proves (1) with L_h as well.

Consequently existing BMC theory gives an alternative route from this
heap-specific linearization to the CLT. The self-contained block proof is
retained because it also exposes a computable variance sequence and a
quantitative approximation. It should not be sold as a new general mechanism
for Gaussian limits on branching structures. This comparison establishes
coverage of the additive Gaussian step; it does not establish priority for
the heap-specific refinements.
