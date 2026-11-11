# Exact formulas, estimates, and what the mean refinement improves

The parameters are defined by exact convergent formulas, with deterministic
numerical certificates. The logarithmic coefficient now has a compact
standard q-Pochhammer expression. No elementary closed forms for these
parameters, or comparable single-product reductions for c, beta, and v,
are currently established.

| Parameter | Exact representation | Approximate value |
|---|---|---:|
| c | Positive single q-series after q-Chu–Vandermonde reduction | 0.0275450710 |
| beta | 2 sum_{K>=0} 2^K(c-c_KK) | 0.19472883 |
| kappa | (q;q^2)_infinity / (3(q^2;q^2)_infinity), q=1/2 | 0.2030499037 |
| v | Monotone block-variance series with explicit geometric tail | 0.0033489307 |

Equivalently kappa=(2/3) integral rho^2, where rho is the density of
sum_{j>=0} Exp(2^j). The [single-product derivation](../../inversions/notes/kappa-product.md) uses
Euler's second sum and is independently checked against that density integral.
The q-series, product, and integral are analytic representations, not elementary
closed forms. Directed rounding
and proved truncation bounds give enclosures rather than statistical confidence
intervals. The coefficients have different certificate widths; the table
prints only useful comparable precision.

For each finite height h, the expectation also has an exact finite rational
formula:

$$E I_h=2^{h+2}\sum_{K=0}^{h-1}2^K c_{K,K}.$$

The finite c_KK are rational phase-race probabilities with rational weights.
Independent enumeration and race recurrences check finite values. The current
asymptotic statement is

$$E I_h=cn^2-\beta n+\kappa\log_2 n+O(1),\quad n=2^{h+1}-1.$$

## Recurrence versus closed form

The constants above are asymptotic moment coefficients, not parameters that
specify the full generating function of I. That finite polynomial is computed
by the frontier recurrence. The finite mean also has an explicit sum-of-products
formula, so its exact definition does not require recursion. See the
[closed-form status and rank formulas](closed-form-status.md) for the precise
distinction, the equivalent q-gamma expression
kappa=sqrt(3)/(6*Gamma_(1/4)(1/2)), and new finite rank-distribution formulas.
The [compact mean reduction](compact-mean.md) now eliminates two indices
from c, giving one positive q-series and a corresponding positive finite
formula. It does not evaluate c as a single product or elementary constant.
No comparable compact reductions for beta, v or the separate swap constant s
have been established by this investigation.

## Which earlier statement is sharpened?

Within this project, the stages were a leading quadratic asymptotic, a linear
correction with O(log^2 n) remainder, and now the explicit positive logarithmic
term with bounded remainder. The latest refinement keeps c and beta unchanged.
It identifies a new asymptotic term; it is not merely a more accurate numerical
estimate of the same coefficients. The pre-logarithmic remainder diverges.
Convergence of the final bounded remainder to a constant is still unproved.

For arbitrary fixed bounded height weights the improved remainder is O(log n),
but a single logarithmic coefficient is not asserted without further structure
on the weights.

No published expansion for this exact statistic has been identified in the
bounded literature review. Consequently this is a sharpening of our earlier
analysis, not a demonstrated improvement over a named published mean theorem.
Other inversion definitions, q-hook statistics, random tree shapes, and heap
construction costs are different observables or models. Similar-looking
expansions for them are not directly comparable. The corrected
[Floyd uniformity statement](../../inversions/notes/heapify-uniformity.md) does identify the output
law of standard Floyd construction with our sampling law, but I remains a
different statistic from construction cost.

The exact finite formulas and certificates are reproducible. The asymptotic
proofs are research-draft arguments with internal checks and reported external
review, not peer-reviewed published theorems. The current scope of the prior-art
comparison is recorded in [novelty assessment](../../inversions/notes/novelty-assessment.md).
