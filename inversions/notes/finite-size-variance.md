# Finite-size variance: exact data, not yet a second-order theorem

Sections 4 and 6 are author proofs with AI checks, not completed human proof
review. They remain outside the manuscript pending the
[prioritized review](review-and-publication-plan.md).

The target is an expansion

$$\operatorname{Var}(I_h)=vn^3-\gamma n^2+o(n^2),\qquad n=2^{h+1}-1.$$

It would imply convergence of d_n=n*(v-Var(I_h)/n^3) to gamma. The current
results prove the leading coefficient v, but do not establish existence of
gamma. The sharper 4^{-K} bound in `variance-tail.md` concerns v-v_K, not d_n;
the finite-h block-approximation errors still have to be controlled at the
second-order scale.

Sections 4-6 (2026-11-30) extend the exact variances from h=8 (n=511) to
h=16 and certified enclosures to h=64 with a four-token race on height
indices, extrapolate gamma (conjecture), and prove a reduction of the
second-order problem to one root-level sequence.

## 1. Extending the exact covariance calculation

The original joint-race program enumerates all ordered pairs of inversion
indicators. The new `finite_variance_orbits.py` first groups one indicator by
its endpoint depths d<e and LCA depth a<d. Its orbit size is
2^{d+e-a-1}. Fix a representative of that orbit and enumerate every second
indicator. Their union of paths is a rooted tree marked by four endpoint tags;
coincident endpoints carry multiple tags.

Sorting the child subtrees canonically removes left/right placement. Every
node retains its original height and hence its original exponential rate.
The common prefix above the LCA of all endpoints can be removed. Multiplying
each resulting shape count by the first orbit's size is valid because rooted
tree automorphisms act transitively on that first orbit and biject the possible
second indicators. Crucially, the four tags remain distinguished; this does
not merge different event orientations.

The shape probability is evaluated once by an exact rational clock race.
Summing multiplicity times probability gives E[I_h^2], and subtracting the
exact squared mean gives the variance. The sum of all shape multiplicities
is checked to equal the square of the number of eligible indicators.

| n | Distinct marked shape types |
|---:|---:|
| 31 | 570 |
| 63 | 2,845 |
| 127 | 10,459 |
| 255 | 31,270 |
| 511 | 80,508 |

This is symmetry compression of an existing exact calculation, not an asserted
optimal asymptotic algorithm. It still enumerates the second indicators for
each first-orbit representative. Outputs through n=511 agree exactly with the independent frontier recurrence;
the n=511 frontier calculation visited 30,251,722 states. Shared endpoints and
asymmetric ancestry relations remain included.

## 2. The observed scaled deficit

The values below use exact finite variances and the interval certificate for v.
The script retains rational interval endpoints; printed values are rounded.

| n | Var(I_h)/n^3 | d_n |
|---:|---:|---:|
| 7 | 0.001311953353 | 0.014258841430 |
| 15 | 0.002199486748 | 0.017241659281 |
| 31 | 0.002727368461 | 0.019268429402 |
| 63 | 0.003022631410 | 0.020556855234 |
| 127 | 0.003181009209 | 0.021326029319 |
| 255 | 0.003263589022 | 0.021762127831 |
| 511 | 0.003305878209 | 0.021999823081 |

Thus 0.0220 describes the last observed scaled deficit. It is not a certified
value of gamma, and the earlier rows still show visible drift. The report also
fits a quadratic in 1/n through the last three exact normalized variances.
That extrapolation is an explicitly assumed model; neither exact input data
nor agreement with v proves its remainder order. For n=127,255,511 it gives
v_fit=0.003348821922524628, about 1.0878e-7 below the certified v, and a
fitted negative linear coefficient of 0.0221532664. Those are model-dependent
extrapolations, not certified asymptotic constants.

## 3. Reproduction of the h<=8 data

```sh
python3 -m inversions.finite_variance_orbits --verify --heights 4 5 6 7 8
python3 -m inversions.finite_size_variance --frontier-511
python3 -m inversions.finite_size_variance --verify
```

The first two commands are substantial exact calculations. Their outputs are
stored as `results/finite-variance-orbits.json` and `results/finite-511.json`.
The third checks saved overlapping variances and creates the finite-size report.

To prove the second-order law, one still needs a convergent expression for the
n^2 contribution; section 6 reduces this to one root-level sequence and
records the failing step. No fitted value is promoted to a theorem here.

## 4. Four-token race: exact variance from O(h^3) height-index states

`token_variance.py` computes E[I_h] and E[I_h^2] without building the tree.

**Setup.** Use independent clocks Exp(lambda_r), lambda_r=2^{r+1}-1, at
height r; the label order is the completion order. For an ordered pair of
vertices (x,y) let kappa(x,y)=1 if they are incomparable, have different
heights, and the shallower one completes later. Then I=(1/2)sum kappa(x,y)
and E[I^2]=(1/4)sum E[kappa(x,y)kappa(x',y')] over ordered pairs of ordered
pairs, shared endpoints included.

**Tokens.** Put four tokens x,y,x',y' on the root. A state lists the occupied
vertices, by height only, with the tokens on each. Occupied vertices form an
antichain (a token leaves a vertex only when its clock completes, taking any
other tokens there with it or stopping them), so by memorylessness the next
completion is occupied vertex z with probability lambda_z/sum lambda. When
z completes, each token on z either stops (its endpoint is z) or enters one
of the two children. These choice sequences are in bijection with endpoint
quadruples, so summing over them sums over all quadruples. On a stop at
height a:

1. If the partner token is on the same vertex (stopping or not), the
   endpoints are equal or ancestor-related and kappa=0: discard.
2. If the partner is pending on another vertex of height j, every endpoint
   below that vertex completes later, so kappa=1 exactly for endpoints of
   height s>a. There are sum_{a<s<=j}2^{j-s}=2^{j-a}-1 of them. The partner's
   endpoint no longer influences any other event, so this count factors out.
   Remove both tokens with this weight.

With no pairs left the value is 1. If no vertex holds tokens of both pairs,
their remaining events depend on clocks in disjoint subtrees, which are
independent, and the value is the product of two one-pair values. This is
the complete correctness argument. Values depend only on heights, so one
memo table serves all h.

**Cost.** A non-factored state has a vertex holding tokens of both pairs,
hence at most three occupied vertices: O(h^3) states, each with at most
3 completions times 3^4 token choices, so O(h^3) arithmetic operations for
Var(I_h) and for all smaller heights together. Measured fresh-table state
counts are 708 at h=8, 9,204 at h=20 and 90,996 at h=44. Exact rationals are
practical to about h=24 (6.7 s, denominators of thousands of digits). Outward
dyadic intervals with 4H+256 bits certify the rest; every weight and transition
ratio is nonnegative, so rounding is monotone. Var=E[I^2]-E[I]^2 is formed by
interval subtraction. The full schedule (H=64) takes about a minute.

**Checks.** Exact agreement with the stored variances for h=2..8 (orbit
enumeration, and the independent frontier recurrence at n=511) and with the
full frontier recurrence for h<=3; the dyadic enclosures contain the exact
rationals for h<=10 in `--verify` and h<=16 in the extended report. A
large-h consistency check: fitting the enclosures alone (section 5) recovers
the independently certified v to 6e-26, inside its certified interval of
width 1.2e-25.

## 5. Finite gamma_h and an extrapolated gamma

gamma_h=n(v-Var(I_h)/n^3) uses the certified v. Its enclosure width is
dominated by n times the width of the v enclosure, not by the variance.

| h | n | Var(I_h)/n^3 | gamma_h (certified finite value) |
|---:|---:|---:|---:|
| 8 | 511 | 0.003305878208541 | 0.021999823080647 |
| 10 | 2,047 | 0.003338089926451 | 0.022191063235598 |
| 12 | 8,191 | 0.003346215340412 | 0.022241509502998 |
| 16 | 131,071 | 0.003348760886352 | 0.022257630594946 |
| 20 | 2,097,151 | 0.003348920086138 | 0.022258647091051 |
| 24 | 33,554,431 | 0.003348930036531 | 0.022258710684105 |
| 28 | 536,870,911 | 0.003348930658433 | 0.022258714659049 |
| 32 | 8,589,934,591 | 0.003348930697301 | 0.02225871490749 |
| 36 | 137,438,953,471 | 0.003348930699731 | 0.0222587149230 |

Exact finite data: gamma_h increases at every computed h and its increments
halve at each step (ratio 0.5 to six digits from h=20). The root-level
increment x_h of section 6 satisfies 2^h(x_h-6v)=-0.064611 to six digits for
every 10<=h<=64.

**Extrapolation (conjecture, not certified).** Fit
Var(I_h)=v n^3-gamma n^2+delta n+(lower terms) by exact linear solves through
consecutive interval midpoints, with v a free unknown. The lower-term
families {1}, {1,1/n}, {n h, 1} and {h^2,h,1} all give, for every window
ending at 52<=h<=64,

$$\gamma\approx0.022258714924047664930,\qquad\delta\approx0.142270135366,$$

identical to 24 printed digits. Windows ending at h=32 differ from this by
at most 3e-18 (the {h^2,h,1} family already agrees to 1e-24 there). The
fitted v equals the certified lower endpoint of v to about 1e-28. The
fitted n log n coefficient decays geometrically to zero (below 1e-12 for
windows ending at h>=52), so the data show no n log n term. The
constant-order remainder grows like h^2 (log^2 n); only the {h^2,h,1} family
models it, and it does not affect gamma at this precision. Error model: if
Var(I_h)=vn^3-gamma n^2+delta n+O(h^2), a window ending at h has gamma error
O(h^2 4^{-h}). This is a numerical extrapolation from certified finite data;
existence of gamma is unproved. Consistency with the decomposition: the
residual coefficients through h=40 (second-order note) have increments
halving at each step and give rho_h->-0.03230550702373, matching
-gamma-3v=-0.03230550702373.

## 6. Reduction to the root-level increment (proved) and the open step

Let L,R be the root's subtrees and C the number of inversions between them.
The root clock cancels from every comparison, the root is never inverted,
and I(L),I(R) are independent. With k=h-1,

$$\operatorname{Var}I_h=2\operatorname{Var}I_{k}+X_h,\qquad
X_h=\operatorname{Var}C+4\operatorname{Cov}(I(L),C),$$

so Var I_h=sum_{l=1}^h 2^{h-l}X_l. Put x_l=X_l/8^l.

**Proposition (proved).** (i) Var I_h=vn^3+O(n^2) if and only if
x_l=6v+O(2^{-l}). (ii) Var I_h=vn^3-gamma n^2+o(n^2) if and only if
2^l(x_l-6v) converges; its limit is then beta=-2gamma-6v.

*Proof.* Write x_l=6v+beta 2^{-l}+e_l 2^{-l}. Then
Var I_h=6v2^h(4^{h+1}-4)/3+beta2^h(2^{h+1}-2)+2^h sum_{l<=h}2^l e_l.
Since n^3=8^{h+1}-12*4^h+O(2^h), the first two terms equal
vn^3+(12v+2beta)4^h+O(2^h). The last is O(4^h) when e_l is bounded and
o(4^h) when e_l->0 (Cesaro). As n^2=4^{h+1}+O(2^h), both "if" directions
follow with -4gamma=12v+2beta. Conversely, substitute the assumed expansion
into X_h=Var I_h-2Var I_{h-1}, using n_h=2n_{h-1}+1,
n_h^3-2n_{h-1}^3=6*8^h+O(4^h) and n_h^2-2n_{h-1}^2=2*4^h+O(2^h). QED.

The data give beta=-0.064611, matching -2gamma-6v=-0.0646110 from the
extrapolated gamma.

**Is Var I_h=vn^3+O(n^2) already proved? No.** The block argument gives
Var/n^3->v with errors of order K^2 2^{-K}+O_K(h/n), and the tail bound
gives d^3(v-v_h)=O(d); neither yields |Var/n^3-v|=O(1/n). In the
[decomposition](second-order-decomposition.md), bounded rho_h=2a_h+b_h is
exactly statement (i). Bounded b_h alone would not bound a_h:
Cauchy-Schwarz gives only |a_h|<=sqrt(d v_h b_h)=O(d^{1/2}).

**Failing step (obligation).** Prove x_l=6v+beta2^{-l}+o(2^{-l}), or the
weaker O(2^{-l}) version. In the token race, X_l is a sum of values of
non-factored states, which depend only on heights. Raising every height by
one doubles each endpoint count and leaves transition ratios unchanged up to
the -1 in lambda_r, a relative O(2^{-min height}) perturbation. The intended
argument is a first-order perturbation expansion of this nearly
translation-invariant recursion. It is not completed: endpoint
multiplicities are dominated by heights near the leaves, where the
perturbation is not small, so the expansion has to be organised around the
leaf-indexed limit model (as in the proof of v), with explicit error sums
over the O(h^3) three-vertex states. An Efron-Stein estimate of Var(R_h)
loses a factor h heuristically and was not pursued to a proof.

```sh
python3 -m inversions.token_variance --verify
python3 -m inversions.token_variance --verify --extended > inversions/results/token-variance.json
```
