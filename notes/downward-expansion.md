# A logarithmic correction and a constant for downward movers

Status: proved below from the verified finite rank formula; new working proof,
not independently reviewed. delta and eta have rational interval certificates.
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

The rates are 2^l-x/2. On 0<=x<=1/2 these coefficients
and their x derivatives are bounded by a constant times 2^(-l(l+1)/2).
For the product derivative use the convergent sum of
q^(j+1)/(1-x q^(j+1)); denominators are at least 3/4.
Therefore the density f_x, its first t derivative, and their x derivatives
converge uniformly on compact positive t intervals, even after the needed
powers of 2^l are inserted. With t(x)=-2 log(1-x)/x,

    eta_r = -[f_x'(t(x))+(x/2)f_x(t(x))]/(1-x).

Since t(x)=2+O(x), eta_r=eta+O(2^-r). In particular
sum_(r>=1)(eta_r-eta) converges absolutely.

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

`python3 downward_expansion.py --verify` checks (1) with exact rational
arithmetic at 255 triples, computes exact finite E D_h through h=9, and
cross-checks the series at 100 and 130 Decimal digits. Agreement of decimals
is not a certificate. The B-series tail after d=D is at most 459136*2^-D;
this alone does not certify all numerical error in (3).

The delta certificate uses the existing path intervals and a geometric outer
tail. The eta certificate encloses -rho_L'(2) and adds 32*2^-L. To justify
the latter, ||rho_L''||_infinity<=32: differentiate the Exp(1) and Exp(2)
measures (total variation 2 and 4), convolve with the Exp(4) density (supremum
4), then with probability measures. The independent omitted path has mean
2^-L. This proves, including truncation and rounding error,

    0.174300579944129044 < delta < 0.174300579944129045,
    0.221136258105353647180925589137 < eta
        < 0.221136258105353647180925589138.

The finite formula predates this note and is independently reviewed. The
uniform asymptotic argument above is new and awaits independent review.
