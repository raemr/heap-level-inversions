# Does the bounded mean remainder converge?

**Status (November 30, 2026):**

| Claim | Label |
|---|---|
| Exact reduction C = 8d - beta - c (Proposition 1) | proved (November 10) |
| The limit d = lim d_K exists, hence C_h converges (Theorem 2) | proved below; author proof, not independently reviewed |
| Series representation of d (Theorem 2) | proved below, same status |
| d_K for K <= 150, c, beta, and C_h for h <= 60 | certified (directed integer rounding plus proved tail bounds) |
| d = 0.0097304006241069939285677251854341070754 and C = -0.14443069650012810560712374954753971690 | numerical evidence (extrapolation); **not certified** |
| d_K - d = ((integral rho^2)/28) K 2^-K + O(2^-K) | numerical evidence with a heuristic explanation; not proved |

This note is not part of the manuscript. Theorem 2 upgrades the earlier
conjecture "C_h converges" to a proved statement, subject to review; the
numerical value of C remains uncertified because no explicit bound on
|d_K-d| is proved.

For the uniformly labelled perfect binary heap of height \(h\), let \(n=2^{h+1}-1\), \(\mu_h=\mathbb E I_h\). The [sharp mean theorem](logarithmic-mean.md) establishes

\[
\mu_h=cn^2-\beta n+\kappa\log_2 n+O(1).
\]

Define the bounded remainder
\[
C_h=\mu_h-cn^2+\beta n-\kappa\log_2 n.
\]

**Corollary (from Proposition 1 and Theorem 2).**
\[
\mathbb E I_h=cn^2-\beta n+\kappa\log_2 n+C+o(1),\qquad C=8d-\beta-c\approx-0.1444306965.
\]
No rate for the o(1) is proved; the data show C_h-C = Theta(h 2^-h).

## 1. Certified finite data

`mean_constant_limit.py` runs the positive phase-race recurrence once over the
whole (K+1)x(K+1) grid of phases, giving every row of c_{K,K} at once in
O(K^2) integer operations. Each transition is a convex combination rounded
down for the lower and up for the upper endpoint, so every value is enclosed.
With cutoff M=300 and 664 fractional bits,

- c is enclosed in an interval of width about 1e-45 (the proved bound
  |c-c_{M,M}| <= (9M^2+21M+16)/(54 4^M) is added); it lies inside the older
  certificate of [the q-series note](mean-q-series.md).
- every d_K=4^K(c-c_{K,K})-(kappa/8)K, 1 <= K <= 150, is enclosed with width
  below 1e-85, using the single-product kappa certificate of
  [kappa-product](kappa-product.md) with N=220.
- beta=2 sum_K 2^K delta_K, with the proved tail
  sum_{K>J} 2^K|delta_K| <= (9J^2+57J+112)/(54 2^J) at J=150:

\[
0.1947288304585671753941418488527873619568<\beta<0.1947288304585671753941418488527873619569.
\]

  The previous certificate in [mean correction](mean-correction.md) had width
  about 1e-9; the new interval lies inside it. Since that width was the whole
  width of the old C_h enclosures (pass 16, finding 1), the finite-height
  residuals are now sharp.
- C_h=T_h-beta-c-kappa log_2 n, T_h=2^{h+2} sum_{K>=h}2^K delta_K, for
  2 <= h <= 60, with the same tail bound and rational log_2 bounds. Every
  interval lies inside the corresponding older enclosure for h <= 14.

| h | certified C_h (rounded to 15 digits) |
|---:|---:|
| 9 | -0.143013946680649 |
| 14 | -0.144368751994327 |
| 20 | -0.144429396680898 |
| 30 | -0.144430694690474 |
| 40 | -0.144430696497833 |
| 60 | -0.144430696500128 |

The JSON gives each endpoint to 30 digits. These are finite facts.

## 2. Numerical form of the convergence

The sequence d_K is strictly decreasing for K <= 150 (certified: each upper
endpoint lies below the previous lower endpoint; not proved for all K). The
increments 2^K(d_K-d_{K-1}) are affine in K to high accuracy for every
K <= 150. An exact three-point fit d_K=d+(aK+b)2^-K through K, K+1, K+2 gives

| window K | fitted d | fitted a |
|---:|---:|---:|
| 20 | 0.0097304006241308... | 0.0108775956 |
| 40 | 0.00973040062410699392856776976... | 0.0108776734117 |
| 60 | 0.009730400624106993928567725185434107137 | 0.0108776734119 |
| 80, 100 | 0.0097304006241069939285677251854341070753975331 | 0.0108776734119 |

The fits from K=80 and K=100 agree to all 45 printed digits, and
d_150 differs from them by about 1e-45, the size of the next term
(a*152+b)2^-150. Hence, **as numerical evidence only**,

\[
d\approx0.0097304006241069939285677251854341070754,\qquad
C=8d-\beta-c\approx-0.14443069650012810560712374954753971690.
\]

The certified C_60 differs from this value by about 3e-18, consistent with
C_h-C=Theta(h2^-h). This refutes nothing and confirms the earlier "about
-0.1444"; the sharper reviewer prediction C ~ -0.14443 (pass 16) also holds.

**Slope (heuristic).** The fitted a agrees with (integral rho^2)/28 =
0.010877673411896939... to 12 digits. Explanation: 4^K sigma_K^2 =
1/12 + 2^-K/28 + O(4^-K), and in Theorem 2's decomposition this term
multiplies sum_{r<=K} J_r = K integral rho^2 + O(1). That the other pieces
contribute only O(2^-K) is not proved.

## 3. Proposition 1: exact reduction to one cutoff limit

This follows from already proved finite-mean identities. Let \(c_{K,K}\) be the finite path-race cutoff coefficient in the [mean correction](mean-correction.md), and put \(\delta_K=c-c_{K,K}\). The exact identity is

\[
\mu_h=cn^2-\beta n-(\beta+c)+T_h,\qquad
T_h=2^{h+2}\sum_{K\ge h}2^K\delta_K.
\]

The [logarithmic mean proof](logarithmic-mean.md) gives
\(\delta_K=\frac{\kappa}{8}K4^{-K}+O(4^{-K})\), so
\(d_K=4^K(c-c_{K,K})-\frac{\kappa}{8}K\) is bounded.

**Proposition 1.** The limits
\(C=\lim_h C_h\) and \(d=\lim_K d_K\) exist simultaneously, and then
\(\boxed{C=8d-\beta-c.}\)

**Proof.** If \(d_K\to d\), substitute \(\delta_K=4^{-K}((\kappa/8)K+d_K)\) into \(T_h\). Writing \(K=h+j\) yields

\[
T_h=\sum_{j=0}^\infty 2^{2-j}
   \bigl((\kappa/8)(h+j)+d_{h+j}\bigr)
=\kappa(h+1)+8d+o(1),
\]
using \(\sum_{j\ge0}2^{-j}=2\), \(\sum_{j\ge0}j2^{-j}=2\), and boundedness of \(d_K\). Since \(\log_2 n=h+1+o(1)\), the limit of \(C_h\) is \(8d-\beta-c\).
Conversely, if \(C_h\to C\), then \(T_h-\kappa(h+1)\to C+\beta+c\), and
\(T_h-\tfrac12T_{h+1}=4^{h+1}\delta_h\) gives
\(4^h\delta_h-(\kappa/8)h\to (C+\beta+c)/8\). \(\square\)

## 4. Theorem 2: the cutoff limit exists

Notation follows [logarithmic-mean.md](logarithmic-mean.md): lambda_j =
2^{j+1}-1, a_j=2^{j+1}, p_r p_s=1/(a_r a_s)=2^{-(r+s+2)}, S_r^{(K)} =
sum_{j=r}^K Exp(lambda_j), S_r the infinite path, p_rs=P(S_s'<S_r),
p_rs^{(K)} its cutoff-K version, f_rs the density of S_r-S_s' and
J_r=-sum_{s<r}p_r p_s f'_rs(0), J_inf=integral rho^2=3 kappa/2. The proof
uses only results proved in that note (the manuscript's proof of
Theorem 1(iii)):

- (2) for 0 <= s < r <= K, the density f_{rs,K} of D=S_r^{(K)}-(S_s^{(K)})'
  has ||f''_{rs,K}||_inf <= 32 a_s^3;
- (5) |J_r-J_inf| <= C(r+1)2^-r, and |J_r| <= 4;
- E|Z|^p <= C_p a_K^{-p} for the omitted difference Z=U-U',
  U=sum_{j>K}Exp(lambda_j), and E Z^2 = 2 sigma_K^2.

**Theorem 2.** d=lim_K d_K exists, and

\[
d=\Omega+\frac1{12}\sum_{r\ge1}(J_r-J_\infty)+\sum_{i\ge0}\sum_{t\ge1}\tau(i,t),
\]

where, with Y=sum_{l>=0}Exp(2^l) and Y' an independent copy,

\[
\Omega=\frac1{12}\sum_{t\ge1}2^t\,\Pr(2^tY'<Y),
\]

and, with independent E_l, E'_l, E''_m, E'''_m ~ Exp(1),

\[
V_{i,t}=\sum_{l=0}^{i}2^lE_l-\sum_{l=0}^{i+t}2^lE'_l,\qquad
\zeta=\sum_{m\ge1}2^{-m}(E''_m-E'''_m),
\]
\[
\tau(i,t)=2^{2i+t-2}\Bigl[\Pr(V_{i,t}+\zeta>0)-\Pr(V_{i,t}>0)+\tfrac13 g_{i,t}'(0)\Bigr],
\]

g_{i,t} being the density of V_{i,t}+zeta. All three series converge
absolutely; |tau(i,t)| <= C 2^{-i-2t}.

**Proof.** *Exact decomposition.* Since c=sum_{r>=1}sum_{s<r}p_rp_s p_rs and
c_{K,K} is the same sum over r <= K with p_rs^{(K)},

\[
4^K\delta_K=\Omega_K+4^K\sum_{r=1}^K\sum_{s<r}p_rp_s(p_{rs}-p_{rs}^{(K)}),
\qquad \Omega_K=4^K\sum_{r>K}\sum_{s<r}p_rp_sp_{rs}.
\]

Define E_rs^{(K)} by p_rs-p_rs^{(K)} = -sigma_K^2 f'_rs(0) + E_rs^{(K)}.
Summing the first part over s gives sigma_K^2 J_r. Therefore, exactly,

\[
d_K=\Omega_K+\Bigl(4^K\sigma_K^2\sum_{r=1}^KJ_r-\frac{\kappa K}{8}\Bigr)+\mathcal T_K,
\qquad \mathcal T_K=\sum_{r=1}^K\sum_{s<r}4^Kp_rp_sE^{(K)}_{rs}.
\]

We show that each of the three pieces converges.

*Step 1: the derivative rows.* Because kappa K/8 = K J_inf/12,

\[
4^K\sigma_K^2\sum_{r\le K}J_r-\frac{\kappa K}8
=\Bigl(4^K\sigma_K^2-\frac1{12}\Bigr)\sum_{r\le K}J_r
+\frac1{12}\sum_{r\le K}(J_r-J_\infty).
\]

Here 4^K sigma_K^2 = sum_{m>=1}(2^{m+1}-2^{-K})^{-2}, and each summand
exceeds 4^{-(m+1)} by at most 4^{-(m+1)}((1-2^{-K-m-1})^{-2}-1) <=
4^{-(m+1)} 2^{1-K-m} (use (1-x)^{-2}-1 <= 4x for x <= 1/4); hence |4^K sigma_K^2-1/12| <= 2^{-K}/7. With |J_r| <= 4
the first product is at most 4K2^-K -> 0. By (5) the second sum converges
absolutely to (1/12)sum_{r>=1}(J_r-J_inf).

*Step 2: the omitted rows.* Put r=K+m (m>=1) and s=r-t (1 <= t <= r).
Then 4^K p_rp_s = 2^{t-2m-2}. Scale by a_r: a_rS_r has the law of
Y^{(r)}=sum_{l>=0}E_l/(2^l-2^{-r-1}), because
lambda_{r+l}/a_r=2^l-2^{-r-1}, and a_rS_s'=2^t a_sS_s'. Thus

\[
\Omega_K=\sum_{m\ge1}\sum_{t=1}^{K+m}2^{t-2m-2}\Pr\bigl(2^tY'^{(K+m-t)}<Y^{(K+m)}\bigr).
\]

*Pointwise limit.* Couple all Y^{(r)} through the same E_l. As r -> inf,
Y^{(r)} -> Y almost surely (the difference is at most
2^{-r}sum_l E_l 2^{-l}/(2^l-1/2)). For fixed (m,t), both indices tend to
infinity with K, and 2^tY'-Y has a density, so the probability tends to
P(2^tY'<Y).

*Domination.* For y>0 and any r, the first two summands of Y'^{(s)} give
P(Y'^{(s)}<y) <= (1-eps)y(2-eps)y <= 2y^2. Since the rates decrease as
eps=2^{-r-1} increases, Y^{(r)} <= Y^{(0)} pathwise, and E(Y^{(0)})^2<inf.
Conditioning on Y^{(r)},

\[
\Pr(2^tY'^{(s)}<Y^{(r)})\le2\cdot4^{-t}\,\mathbb E(Y^{(0)})^2 .
\]

So the (m,t) term is at most C2^{-t-2m}, summable over m>=1, t>=1.
Dominated convergence gives Omega_K -> Omega, and summing 2^{-2m-2} over m
gives the factor 1/12.

*Step 3: the Taylor remainder; domination.* Let F be the distribution
function of D, with density f_{rs,K}. Then
p_rs-p_rs^{(K)} = F(0)-E F(-Z). Taylor's formula with integral remainder
(f'_{rs,K} is Lipschitz by (2)) and the symmetry of Z, which kills the odd
first-order term, give

\[
|p_{rs}-p_{rs}^{(K)}+\sigma_K^2f'_{rs,K}(0)|\le\frac{32a_s^3}{6}\mathbb E|Z|^3.
\]

Also f'_rs(0)=E f'_{rs,K}(-Z), so |f'_rs(0)-f'_{rs,K}(0)| <=
32a_s^3 E|Z|. Together with sigma_K^2 <= C a_K^{-2},
|E_rs^{(K)}| <= C a_s^3/a_K^3 for all 0 <= s < r <= K. Put r=K-i
(0 <= i <= K-1) and s=r-t (1 <= t <= K-i). Then 4^Kp_rp_s=2^{2i+t-2} and
a_s/a_K=2^{-i-t}, so

\[
\tau_K(i,t):=4^Kp_rp_sE^{(K)}_{rs},\qquad |\tau_K(i,t)|\le C\,2^{-i-2t},
\]

summable over i>=0, t>=1.

*Step 4: the Taylor remainder; pointwise limit.* Fix (i,t) and let K -> inf.
The quantity E_rs^{(K)} is invariant under multiplying all times by a_K.
After scaling, D becomes

\[
V_K=\sum_{l=0}^{i}\frac{E_l}{2^{-l}-2^{-K-1}}-\sum_{l=0}^{i+t}\frac{E'_l}{2^{-l}-2^{-K-1}},
\]

because lambda_{K-l}/a_K=2^{-l}-2^{-K-1}; Z becomes
zeta_K=sum_{m>=1}(E''_m-E'''_m)/(2^m-2^{-K-1}); and
sigma_K^2 f'_rs(0)=s_K^2 g_K'(0), where s_K^2=E zeta_K^2/2=a_K^2 sigma_K^2
and g_K is the density of V_K+zeta_K. Thus

\[
E^{(K)}_{rs}=\Pr(V_K+\zeta_K>0)-\Pr(V_K>0)+s_K^2g_K'(0).
\]

Under the displayed coupling V_K -> V_{i,t} and zeta_K -> zeta almost surely,
and s_K^2 -> sum_{m>=1}4^{-m}=1/3. Since V_{i,t} has a density,
P(V_{i,t}+zeta=0)=P(V_{i,t}=0)=0, so both probabilities converge.

For the derivative, let h_K and h be the densities of V_K and V_{i,t}. Each
is a sum of at least three independent signed exponentials (i+1 >= 1
positive, i+t+1 >= 2 negative) with all rates at most 1. Their
characteristic functions satisfy |phi_K(u)| <= (1+u^2)^{-3/2}, so
|u phi_K(u)| is integrable uniformly in K, and phi_K -> phi pointwise.
Fourier inversion and dominated convergence give
||h_K'-h'||_inf <= (2 pi)^{-1} integral |u||phi_K-phi| du -> 0, with h'
bounded and continuous. Since g_K'(0)=E h_K'(-zeta_K), bounded convergence
gives g_K'(0) -> E h'(-zeta)=g_{i,t}'(0). Hence tau_K(i,t) -> tau(i,t).

*Conclusion.* Steps 3-4 and dominated convergence over (i,t), with the
indicator {t <= K-i} increasing to 1, give T_K -> sum tau(i,t). Together
with Steps 1-2, d_K converges to the displayed sum. \(\square\)

**What the proof does not give.** It is qualitative: the constants C in
(2), (4), (5) are not explicit, and Steps 2 and 4 give convergence without a
rate. So it yields no certified interval for d or C.

**Numerical check of the decomposition.** The script evaluates J_r for
r <= 60 in 60-digit Decimal arithmetic from the infinite coefficients of
[mean-q-series](mean-q-series.md):
f'_rs(0)=-sum_{k>=r}A_{r,k}lambda_k^2 L_s(lambda_k). It finds
(J_r-J_inf)2^r -> about -0.67, consistent with (5), and each of the three
pieces converges separately:

| K | Omega_K | derivative-row piece | T_K |
|---:|---:|---:|---:|
| 10 | 0.05073841 | -0.04337264 | 0.00247766 |
| 30 | 0.0507624758992 | -0.0435152004984 | 0.0024831255336 |
| 60 | 0.05076247592218572 | -0.04351520083691057 | 0.00248312553883185 |

T_K is obtained by subtraction, so the table checks the first two limits and
the existence of the third; it is not an independent evaluation of tau.

## 5. Remaining obligations

1. **Independent review** of Theorem 2 before any manuscript use.
2. **Certified C.** Needs an explicit bound |d_K-d| <= e_K with e_150 small.
   Ingredients: explicit constants in (2) (already explicit), in the
   perturbation estimate (4) and hence in (5); a rate in Step 2 (perturbation
   of P(2^tY'<Y) in eps, with the 4^-t factor retained); a rate in Step 4.
   Even a crude e_K=O(K^2 2^{-K/4}) with explicit constant would certify C
   to about 10 digits from the existing d_150 enclosure.
3. **Rate.** Prove d_K-d=((integral rho^2)/28)K2^-K+O(2^-K), which would give
   C_h-C=Theta(h2^-h).
4. **Closed form.** No closed form for d or C is known; none is claimed.

## Reproduce

```sh
python3 -m inversions.mean_constant_limit --verify > inversions/results/mean-constant-limit.json
python3 -m inversions.mean_constant_probe --verify --json
```

The first takes a few seconds. Its `--verify` checks the recurrence against
exact rational c_{K,K} for K <= 7, containment of the new c, beta and C_h
intervals in the older certificates, strict decrease of d_K for K <= 150 (certified),
agreement of the fitted slope with (integral rho^2)/28 to 1e-9, stability of
the extrapolated d across windows, the J_r decay, and separate convergence of
the decomposition. Outputs: [mean-constant-limit.json](../results/mean-constant-limit.json)
and the older [mean-constant-probe.json](../results/mean-constant-probe.json).

**Provenance:** Proposition 1 and the h <= 14 table come from the November 10
conversation. Section 1-2 data, Theorem 2 and its proof were added on
November 30, 2026 by an agent session; they are author work, not review.
