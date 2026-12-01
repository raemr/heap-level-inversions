# A fluctuation theorem for downward movers and heap repair

Status: author proof, adversarially reviewed in AI
[pass 16](../../reviews/2026-11-11-pass-16-6a368c4.md) with no gap found (a model
instance, not an external human referee). This note claims the CLT,
strict positivity, and variance convergence with the arguments below; its
finite checks are diagnostics, not proofs. It is not an independent review
pass. No novelty claim or certified numerical value of the variance is made.

For n=2^(h+1)-1 and a uniform perfect binary heap, let D_h count downward
movers, S_h the minimum arbitrary-swap repair count, and R_h the specified
greedy planner in `linear_repair.py`. Intermediate states need not be heaps.
There is a constant 0<sigma_D^2<infinity such that, for U=D,S,R,

    (U_h-delta*n)/sqrt(n) -> Normal(0,sigma_D^2),
    Var(U_h)/n -> sigma_D^2.                         (1)

The variance assertions use L2 arguments below. They are not inferred from
weak convergence or from the previous first-moment excess bound.

The proof uses the stopped-address coupling and defect bounds from
[repair localization](repair-localization.md). It does not use P1's exact
optimizer or the exponential-moment disproof. The new steps are a centered
rank-tail estimate, fixed-level threshold linearization in L2, a block CLT,
and a positivity argument using leaf clocks.

## 1. An exact centered-tail bound in the rank model

Index levels by height above the leaves, r=0,...,h. Set

    N_(h,r)=2^(h-r),   k_(h,r)=2^(h-r+1)-1,
    D_(h,r)=N_(h,r)-#{height-r vertices among the first k_(h,r) labels}.

Thus D_h=sum_(r=1)^h D_(h,r). Define D_h^K=sum_(1<=r<=min(K,h)) D_(h,r)
and T_(h,K)=D_h-D_h^K. If K>=h this tail is zero. Otherwise put L=h-K and
m=2^L-1. The whole tail is determined by the first m accepted vertices in
the address sampler of repair-localization Section 2, and 0<=T_(h,K)<=m.

**Lemma 1.** For every 0<=K<h,

    Var(T_(h,K)) <= 24*2^(h-K),
    n^-1 Var(T_(h,K)) <= 24*2^-K.                  (2)

Proof. First use only M independent raw addresses, stopping each rank
profile at its required size or at the end of that finite stream. Call the
result T^M. Deleting a raw address changes each stopped level profile by at
most one; replacing one changes it by at most two, including when the
stream ends early (the existing stopped-profile coupling).

For replacement of raw address j, let s be the number of successes before
j, capped at m. Already-completed profiles cannot change. With

    L(s)=#{d in {1,...,L}: 2^d-1>s},

the replacement changes T^M by at most 2 L(s). Finite-input Efron-Stein
therefore gives Var(T^M)<=2 sum_(j<=M) E L(s_(j-1))^2. In the original
stream, the mean number of raw draws spent at any success count s<m is
n/(n-s)<=2, because m<n/2. Hence

    Var(T^M) <= 4 sum_(s=0)^(m-1) L(s)^2
      =4 sum_(d,e=1)^L min(2^d-1,2^e-1)
      =4[6*2^L-L^2-4L-6] <=24*2^L.

The finite-stream functions converge almost surely to T_(h,K) and are
bounded by m. Passing to L2 proves (2). This explicitly justifies the use
of an unbounded raw stream; Efron-Stein was applied only to finite inputs.

In particular the centered omitted contribution has norm at most
sqrt(24)*2^(-K/2) after division by sqrt(n), uniformly in h. No uncentered
bound such as E T_(h,K)=O(n*2^-K) could serve this purpose.

## 2. Occupation times and local empirical increments

Use the original independent clocks Exp(lambda_r), lambda_r=2^(r+1)-1.
Let C_(h,r)(t) count height-r vertices occupied by time t, and C_h(t) count
all occupied vertices. Write F_(r,h), f_(r,h) for a single height-r path's
CDF and density, and F_r,f_r for the corresponding infinite path.

At j occupied vertices the frontier clock rates sum to n-j. The next waiting
time is Exp(n-j), independently of the winning frontier vertex. Iterating
shows that the ordered occupation times have the law of the order statistics
of n independent Exp(1) variables, independently of the heap labeling.
Thus C_h is the usual exponential empirical-count process and

    E C_h(t)=n F(t),   F(t)=1-exp(-t).

**Lemma 2.** For fixed r and 0<=a<b, delta_t=b-a<=1,

    Var(C_(h,r)(b)-C_(h,r)(a))
        <= C_r n(delta_t+delta_t^2),                (3)

with C_r finite and independent of h. The same statement holds for C_h.

Proof. Diagonal terms sum to at most N_(h,r)lambda_r delta_t<=n delta_t.
For distinct vertices of height r with LCA height ell, condition on their
common path A=sum_(s=ell)^h Exp(lambda_s). The two private paths are iid
and independent, so their interval-indicator covariance is Var p(A).
At ell=r+1, p is between 0 and lambda_r delta_t. For ell>=r+2, the private
path includes Exp(lambda_r) and Exp(lambda_(r+1)); its zero-extended density
is globally Lipschitz with constant K_r=2 lambda_r lambda_(r+1). This follows
by convolving the derivative measure of the first exponential (total
variation 2 lambda_r) with the second density (supremum lambda_(r+1)).
Consequently p is Lipschitz with constant K_r delta_t, and

    Var p(A) <= K_r^2 delta_t^2 Var(A)
             <= (4/3) K_r^2 delta_t^2 4^-ell.

There are exactly 2^(h-ell)*2^(2(ell-r-1)) unordered endpoint pairs with
this LCA height. Summing the geometric bound over ell proves (3), including
the factor two for off-diagonal covariance. For C_h, the iid empirical-count
law proves the assertion directly.

We will also use f_(r,h)<=lambda_r and, for h>=r+1,
|f_(r,h)'|<=K_r. The same convolution argument gives these bounds. Coupling
with the omitted infinite path gives uniformly in t

    |F_(r,h)-F_r|<=lambda_r 2^-h,
    |f_(r,h)-f_r|<=K_r 2^-h.                        (4)

## 3. Fixed-level threshold correction in L2

Put q_r=-log(1-2^-r), p_r=2^(-r-1), and

    a_r = p_r f_r(q_r)/F'(q_r) > 0.

For every fixed K, define the centered fixed-time statistic

    Y_(h,K)=sum_(r=1)^K {
       -[C_(h,r)(q_r)-E C_(h,r)(q_r)]
       +a_r[C_h(q_r)-n*2^-r] }.

**Lemma 3.** With K fixed and h growing,

    ||D_h^K-E D_h^K-Y_(h,K)||_2 = o(sqrt(n)).        (5)

Proof. Let Q_(h,r) be the k_(h,r)-th occupation time. There are no ties,
C_h(Q_(h,r))=k_(h,r), and k_(h,r)-n*2^-r=2^-r-1=O(1).
Take epsilon_n=log(n)/sqrt(n). The binomial Chernoff bound at
q_r+-epsilon_n implies

    P(|Q_(h,r)-q_r|>epsilon_n)
       <=2 exp(-c_r log(n)^2)                      (6)

for all sufficiently large n. This follows because the binomial mean differs
from k_(h,r) by at least (F'(q_r)/2)n epsilon_n on either side. For a binomial
B, the bound E exp(t(B-E B))<=exp(n t^2/8) and exponential Markov give
P(|B-E B|>=x)<=2 exp(-2 x^2/n). Apply this at the two fixed endpoints;
no Gaussian approximation is used.

For either centered process Z(t)=C_(h,r)(t)-E C_(h,r)(t) or
Z(t)=C_h(t)-nF(t), divide this window into M=ceil(n^(1/8)) equal cells.
Monotonicity of the count process bounds the supremum of
|Z(t)-Z(q_r)| by the maximum over mesh endpoints plus the largest expected
count increment in one cell. By (3) and the density bounds,

    E sup_(|t-q_r|<=epsilon_n)|Z(t)-Z(q_r)|^2
      <= C_r[M n epsilon_n + n^2 epsilon_n^2/M^2]
       =o(n).                                     (7)

On the event in (6)'s complement, use C_h(Q)=k and Taylor-expand its mean
CDF. Equations (7) and n epsilon_n^2=log(n)^2=o(sqrt(n)) give

    n F'(q_r)(Q-q_r)=k_(h,r)-C_h(q_r)+o_L2(sqrt(n))

on that event. Applying (7) and the same Taylor bound to the height-r count,
then (4), yields

    D_(h,r) = N_(h,r)-C_(h,r)(q_r)
             +a_r[C_h(q_r)-k_(h,r)]+o_L2(sqrt(n)).  (8)

The remainder in (8) is bounded by C_r n on the exceptional event, since
all counts are bounded by n. Its squared expectation there is o(n) by (6).
Thus (8) holds globally in L2; no bound on the value of Q on the exceptional
event is needed. Subtract expectations and sum the finitely many r<=K to
obtain (5). Centering the remainder is legitimate precisely because it is
o_L2(sqrt(n)). The positive global correction in (8) is essential.

## 4. A fixed-time block CLT with variance convergence

Let

    H_(h,K)=-sum_(r=1)^K C_(h,r)(q_r)+sum_(r=1)^K a_r C_h(q_r),
    W_K=sum_(r=1)^K (1+a_r).

Then Y_(h,K)=H_(h,K)-E H_(h,K).

**Resampling estimate.** Resample one clock at height ell, whose subtree
has m=lambda_ell vertices. All occupation times in that subtree shift by
Delta=E'-E; other times stay fixed. Conditional on E,E' and the ancestors,
the m-1 remaining forest occupation times are the order statistics of
m-1 iid Exp(1) variables, independently of E,E'. The number crossing any
fixed threshold is bounded by 1+B, where B is conditionally binomial with
success probability at most min(1,|Delta|). Since
E|Delta|=1/m and E Delta^2=2/m^2,

    E(number crossing)^2 <=1+3(m-1)/m+2(m-1)^2/m^2<=6.

The height-restricted count crosses no more vertices than the whole subtree.
Minkowski's inequality therefore gives E(H-H_resampled)^2<=6 W_K^2,
uniformly in the resampled height and h.

Retain all clocks at heights <=L, L>=K. Conditional Efron-Stein on the
remaining independent clocks gives

    E Var(H_(h,K) | clocks at heights <=L)
        <=3 W_K^2 (2^(h-L)-1).                     (9)

The conditional expectation is a sum of independent, identically distributed
block functions, plus a constant from vertices above the blocks. For a block
of height L, average its score over the missing parent-path time
A_(L,h)=sum_(s=L+1)^h Exp(lambda_s). Linearity suffices here; these parent
paths need not be independent across blocks. For fixed L, their common law
converges to A_L=sum_(s>L) Exp(lambda_s). The block functions converge in L2
by dominated convergence (there are finitely many bounded threshold terms
and continuous occupation times). The triangular iid block CLT, including
the zero-variance case, now gives limiting variance

    v_(K,L)=Var(b_(K,L)(Z))/2^(L+1),

where b_(K,L)(Z) is the score of one height-L block averaged over A_L.
The block functions are bounded for fixed K,L, so Lindeberg is immediate.

The retained-clock sigma-fields are nested in L. Conditional variance
decomposition and (9) show that v_(K,L) increases to a finite sigma_K^2,
that Var(H_(h,K))/n -> sigma_K^2, and that

    0<=sigma_K^2-v_(K,L)<=3 W_K^2 2^-L.            (10)

For completeness, at fixed L the variance of the conditional expectation
divided by n tends to v_(K,L); the nonnegative residual variance is bounded
by (9)/n. Letting L grow squeezes the liminf and limsup together. The same
L2 residual bound transfers characteristic functions from the block CLT,
giving Y_(h,K)/sqrt(n) -> Normal(0,sigma_K^2). By (5), both the CLT and
variance limit hold for D_h^K centered at its own expectation.

## 5. Strict positivity and passage to all levels

Condition H_(h,K) on every nonleaf clock. Its remaining random contribution
is the sum over independent leaf clocks of

    phi_K(T)=sum_(r=1)^K a_r 1_(T<=q_r).

All a_r are positive. Conditional covariances of these nested indicators
are nonnegative. For K>=1, writing V for a leaf's parent time and
u(V)=(1-exp(-(q_1-V))) 1_(V<q_1), conditional variance is consequently at
least a_1^2 u(V)(1-u(V)) per leaf. Therefore, for every K>=1,

    sigma_K^2 >= c_0
      :=(a_1^2/2) E[u(X_1)(1-u(X_1))] >0,          (11)

where X_1 has CDF F_1. Its density is positive on (0,infinity), so the
expectation is strictly positive. This explicitly rules out cancellation
after the random-threshold correction; no raw-count variance is substituted
for the corrected variance.

Now (2) bounds the L2 distance between centered D_h/sqrt(n) and centered
D_h^K/sqrt(n) by sqrt(24)*2^(-K/2). The standard deviations sigma_K form a
Cauchy sequence: compare two truncations through D_h and use this bound,
then take h to infinity. Let their limit be sigma_D. The same triangle
inequality proves Var(D_h)/n -> sigma_D^2, and the characteristic-function
bound transfers the finite-K CLTs to D_h. Equation (11) gives sigma_D^2>=c_0.
The K=0 version of (2) even gives the crude upper bound sigma_D^2<=12.
An effective variance representation is

    sigma_D = lim_(K->infinity) lim_(L->infinity) sqrt(v_(K,L)),
    |sigma_D-sqrt(v_(K,L))|
       <=sqrt(24)*2^(-K/2)+sqrt(3)*W_K*2^(-L/2).    (12)

No numerical evaluation of this constant is certified here. The previously
proved mean expansion E D_h=delta*n-eta*h+C_D+o(1) changes the CLT centering
to delta*n because h=o(sqrt(n)).

## 6. Second moments of the defect and transfer to S_h,R_h

The existing deterministic bounds are 0<=S_h-D_h<=R_h-D_h<=B_h. We now
extract a second-moment consequence from localization Sections 3-4, rather
than inferring variance convergence from a first-moment estimate.

For gap g>=2 and physical lower depth d>=g, let N=2^d and
Y_(d,g)=(A_ji-A_ij)_+, so 0<=Y_(d,g)<=N*2^-g and
E Y_(d,g)<=F_g(N), in the notation of that note. Consequently

    ||Y_(d,g)||_2 <= sqrt(N*2^-g F_g(N)).

Write alpha_g=c_g^2/1024 and take
T_g=max(65536/c_g^2, 2 alpha_g^-1 log(2/r_g)). Below T_g, the dyadic sum
of these norms is at most 2 T_g sqrt(2^-g r_g). Above T_g use
F_g(N)<=2N exp(-alpha_g N), then split off half its exponential:
exp(-alpha_g N/4)<=sqrt(r_g/2). The remaining dyadic sum of
N exp(-alpha_g N/4) is at most a universal constant times T_g, because
alpha_g T_g>=64. Thus

    sum_(d>=g)||Y_(d,g)||_2
        <=C T_g sqrt(2^-g r_g).

Since log(1/c_g)=O(g^2+g log g) and
r_g<=8*2^-g exp(-2^(g-3)), the sum over g of the last bound times g is
finite. Minkowski proves sup_h E B_h^2<infinity. These very conservative
bounds are used only for finiteness, not numerical precision.

Thus ||S_h-D_h||_2 and ||R_h-D_h||_2 are uniformly bounded. Their centered
versions divided by sqrt(n) tend to zero in L2. Both the CLT and variance
limits transfer, proving (1) for all three counts. The earlier warning that
a CLT alone does not imply variance convergence remains correct; the new
second-moment argument is what supplies it here.

## 7. Reproduction and review targets

```sh
python3 -m repair.repair_clt --verify
```

This standard-library script reproduces `results/repair-clt.json`. It uses an
exact frontier-profile moment DP through height 5, checks it against direct
seven-node labeling enumeration, checks the dyadic sensitivity sum, and
encloses a_1 away from zero using rational finite-path coefficients and a
proved density tail bound. These checks do not certify sigma_D numerically
and do not replace the proofs above.

Review priorities: the finite-stream-to-stopped-stream step in Lemma 1;
the LCA increment covariance estimate; the global L2 treatment of exceptional
quantile events in Lemma 3; the iid forest-count argument in (9); and the
second-moment extraction in Section 6. These are author proofs, not a new
tagged review pass. The clock representation, stopped-profile coupling,
defect bounds, and mean expansion are the previously reviewed inputs.
