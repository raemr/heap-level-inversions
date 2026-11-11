# A logarithmic correction and a constant for downward movers

Status: working proof from the verified finite rank formula. Adversarial pass 8
checked the derivation except the uniform derivative estimate in Section 2;
the explicit estimate below fills that gap and was independently verified in
pass 11 at 6abc322.
delta and eta have rational interval certificates.
C_D is an uncertified numerical evaluation of an explicit convergent series.

Let n=2^(h+1)-1, m=n+1. With notation from [closed-form-status](closed-form-status.md),
write b_(r,j) for its infinite survival coefficients (called a_(r,j) there),
T_r(y)=sum_(j>=r)b_(r,j)y^lambda_j, and lambda_j=2^(j+1)-1.
For r>=1 let x=2^-r, y=1-x, p_r=x/2, and

    eta_r=x^2 y T_r''(y)/4.

Let Y=sum_(l>=0) Exp(2^l), with density rho, and eta=-rho'(2).
Then

    E D_h = delta n - eta h + C_D + o(1),
    delta = sum_(r>=1) p_r T_r(1-2^-r),
    eta = 0.22113625810535364718092558913794997...,
    C_D approximately -0.46134449778597635.

The last decimal is not a certified enclosure. No rate for the o(1) is claimed.

## 1. A uniform multiplier bound

The exact contribution of height r is
e_(h,r)=2^(h-r) P(R_(h,r)>2^(h-r+1)-1). The coefficient ratio between
the finite and infinite path is

    b_(r,j)^(h)/b_(r,j) = prod_(e=0)^j (1-2^e/m).

Thus the multiplier of b_(r,j)y^lambda in the rank tail is

    H = prod_(e=0)^j(1-2^e/m)
        * binom(my,lambda)/[binom(m-1,lambda)y^lambda],
    lambda=2^(j+1)-1,

with H=0 for j>h or lambda>my. Put ell=j-r, z=1/(mx),
A=x lambda(lambda-1)/(2my). We prove

    |H-1+A| <= 512 * 16^ell * z^2.                  (1)

When lambda/m<=1/4, all factors are positive. At x=0 the binomial factors
telescope, giving H_0=prod(1-2^e/m)/(1-lambda/m). Since the product is at
least 1-lambda/m and its logarithm is at most -lambda/m,

    0 <= log H_0 <= (2/3)lambda^2/m^2.

The remaining logarithm is sum_(t=0)^(lambda-1) log(1-b_t), where
b_t=xt/[y(m-t)]<=1/3. Using
0<=-log(1-b)-b<=b^2/[2(1-b)], and summing t and t^2, gives

    log H=-A+E,
    |E| <= (2/3)lambda^2/m^2 + 16x lambda^3/m^2.

Also log H<=log H_0<=1/24. Consequently
|H-(1-A)|<=2|E|+A^2/2. Substituting lambda<=2^(ell+1)/x, y>=1/2
bounds this by 270*16^ell*z^2, less than (1).

For lambda/m>1/4, H<=e: the binomial ratio is at most
[my/(m-1)]^lambda, the prefactor is at most 1, and lambda<=m-1 whenever
H is nonzero. Hence |H-1+A|<=4+A. Now 2^ell*z>1/8 and
A<=4*4^ell*z, so 4+A<=288*16^ell*z^2. The same estimate applies when
j>h and H=0. This proves (1) on the full domain.

For r>=1, |b_(r,r+ell)|<=17*2^(-ell(ell+1)/2), using
prod_(j>=1)(1-2^-j)>=9/32. Also
sum_(ell>=0)16^ell 2^(-ell(ell+1)/2)<211 (sum through ell=9 and a geometric
bound on its remaining successive ratios suffice). Multiplying (1) by
mx/2 and summing the spectral terms therefore gives

    R_(h,r):=e_(h,r)-m p_r T_r(y)+eta_r,
    |R_(h,r)| <= 918272/(mx) = 459136*2^(r-h).       (2)

This is the needed uniform bound, not a fixed-r expansion silently summed.

## 2. Limit of the per-level correction

Let q=1/2 and Q_l=prod_(j=1)^l(1-q^j). The survival coefficients of the
scaled path Z_r=2^(r+1)X_r, as functions of x=2^-r, are

    b_l(x)=(-1)^l q^(l(l+1)/2) (x/2;q)_infinity
           /[(1-x q^(l+1)) Q_infinity Q_l],

Put w_l=2^(-l(l+1)/2), a_l(x)=2^l-x/2, and cancel the factor
1-x q^(l+1) from the product in b_l. For 0<=x<=1/2,

    |b_l(x)| <= (32/9)^2 w_l < 17 w_l,
    |b_l'(x)| <= |b_l(x)| sum_(k>=1,k!=l+1) 2^-k/(1-x 2^-k)
               <= (4/3)|b_l(x)| < 23 w_l.             (2a)

Here Q_infinity,Q_l>=9/32, every remaining product factor is at most 1,
and all denominators in the logarithmic derivative are at least 3/4.
The infinite product and its derivative converge uniformly on this x interval:
the absolute logarithmic derivative tail is at most (4/3) sum_(k>N)2^-k.

Define M_k=sum_(l>=0)2^(kl)w_l. The ratio of its successive terms is
2^(k-l-1), so M_k is finite for every fixed k. For the bounds below, summing
l=0,...,10 and bounding the remaining tail by

    2^(11k-66)/(1-2^(k-12))

gives, with exact rational arithmetic, M_1<3, M_2<7, M_3<27.
The density series is

    f_x(t)=sum_(l>=0)b_l(x)a_l(x)exp(-a_l(x)t).

Since 0<a_l(x)<=2^l, (2a) gives the following uniform bounds on the entire
rectangle 0<=x<=1/2, 2<=t<=3:

    |f_x(t)| <= 17 M_1,
    |partial_t f_x(t)| <= 17 M_2,
    |partial_t^2 f_x(t)| <= 17 M_3,
    |partial_x f_x(t)| <= 57 M_1,
    |partial_x partial_t f_x(t)| <= 66 M_2.           (2b)

For example the last bound follows termwise from
(23 a_l^2 + 17 a_l + (17t/2)a_l^2)w_l exp(-a_l t)
<=66*2^(2l)w_l; the preceding x derivative similarly uses
23 a_l+17/2+(17t/2)a_l<=57*2^l. These summable majorants prove uniform
convergence of the series and the stated derivatives, justifying termwise
differentiation, including at x=0 by the right derivative.

With t(0)=2 and t(x)=-2 log(1-x)/x for x>0,

    eta_r = -[f_x'(t(x))+(x/2)f_x(t(x))]/(1-x).

The logarithm series gives 0<=t(x)-2<=x/(1-x)<=2x, so t(x) stays in [2,3].
At x=0 the density is rho, and eta=-partial_t f_0(2). By (2b), changing x
at fixed t and then t at fixed x gives

    |partial_t f_x(t(x))-partial_t f_0(2)|
        <= (66 M_2+34 M_3)x.

Substitute this in the displayed identity for eta_r and use 1/(1-x)<=2:

    |eta_r-eta| <= (166 M_2+68 M_3+17 M_1)x
                 < 3049 x <= 3100*2^-r.             (2c)

This proves absolute convergence and the explicit tail bound

    sum_(r>R)|eta_r-eta| <= 3100*2^-R,  R>=0.

## 3. Boundary contribution and the constant

At fixed depth d=h-r, the label of a given vertex converges in law to

    Q_d = 1 + sum_(u=1)^d Geom(2^-u),

with independent geometric variables supported on 1,2,... . In the limiting
digital search tree, after the parent is occupied, the first subsequent
address with the chosen prefix arrives after this geometric waiting time.
Successive waiting times use disjoint portions of the independent address
sequence. Finite-prefix convergence also follows directly from frontier
probabilities (2^(h-d+1)-1)/(n-j) -> 2^-d at fixed d,j.

Writing t=P(Y>2), (2) tends at depth d to

    B_d = 2^d[P(Q_d>2^(d+1)-1)-t]+eta,
    |B_d| <= 459136*2^-d.

The same majorant holds before taking the limit, so dominated convergence
applies to sum_r R_(h,r), reindexed by d. Finally
m sum_(r>h)p_r T_r(1-2^-r) -> t, because T_r(1-2^-r)->t and the scaled
weights sum to one. Combining these observations proves the theorem with

    C_D = delta - t - sum_(r>=1)(eta_r-eta) + sum_(d>=0)B_d.             (3)

This also specifies which convention is used: replacing h by log_2 n changes
the constant to C_D+eta, since h=log_2(n+1)-1.

## 4. Reproduction and remaining limits

`python3 -m repair.downward_expansion --verify` checks (1) with exact rational
arithmetic at 255 triples, computes exact finite E D_h through h=9, and
cross-checks the series at 100 and 130 Decimal digits. It also checks the
majorants M_1,M_2,M_3 by exact rational summation with geometric tails, and
the coefficient-ratio identity against independently formed finite-path
coefficients at two truncation heights. Agreement of decimals is not a
certificate. The eta-series tail after r=R is at most 3100*2^-R and the
B-series tail after d=D is at most 459136*2^-D. These tail bounds alone do
not certify rounding or spectral truncation error in the evaluation of (3).

The delta certificate uses the existing path intervals and a geometric outer
tail. The eta certificate encloses -rho_L'(2) and adds 32*2^-L. To justify
the latter, ||rho_L''||_infinity<=32: differentiate the Exp(1) and Exp(2)
measures (total variation 2 and 4), convolve with the Exp(4) density (supremum
4), then with probability measures. The independent omitted path has mean
2^-L. This proves, including truncation and rounding error,

    0.174300579944129044 < delta < 0.174300579944129045,
    0.221136258105353647180925589137 < eta
        < 0.221136258105353647180925589138.

The finite formula predates this note and is independently reviewed. Pass 8
checked the multiplier bound, boundary limit and constants; the added uniform
derivative estimate (2a)-(2c) was subsequently checked line by line in pass 11.
