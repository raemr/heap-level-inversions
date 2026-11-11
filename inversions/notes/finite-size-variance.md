# Finite-size variance: exact data, not yet a second-order theorem

The target is an expansion

$$\operatorname{Var}(I_h)=vn^3-\gamma n^2+o(n^2),\qquad n=2^{h+1}-1.$$

It would imply convergence of d_n=n*(v-Var(I_h)/n^3) to gamma. The current
results prove the leading coefficient v, but do not establish existence of
gamma. The sharper 4^{-K} bound in `variance-tail.md` concerns v-v_K, not d_n;
the finite-h block-approximation errors still have to be controlled at the
second-order scale.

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

## 3. Reproduction and outstanding analytic step

```sh
python3 -m inversions.finite_variance_orbits --verify --heights 4 5 6 7 8
python3 -m inversions.finite_size_variance --frontier-511
python3 -m inversions.finite_size_variance --verify
```

The first two commands are substantial exact calculations. Their outputs are
stored as `results/finite-variance-orbits.json` and `results/finite-511.json`.
The third checks saved overlapping variances and creates the finite-size report.

To prove the second-order law, one still needs a convergent expression for the
n^2 contribution, including its covariance with the leading projection and the
quadratic remainder. Merely bounding the approximation by O_K(n log n) is
insufficient at that scale. No fitted value is promoted to a theorem here.
