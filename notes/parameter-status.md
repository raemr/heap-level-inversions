# Exact formulas, estimates, and what the mean refinement improves

The parameters are defined by exact convergent formulas, with deterministic
numerical certificates. No elementary closed forms, or reductions of all of
them to familiar named constants, are currently established.

| Parameter | Exact representation | Approximate value |
|---|---|---:|
| c | Absolutely convergent q-series / independent path-race sum | 0.0275450710 |
| beta | 2 sum_{K>=0} 2^K(c-c_KK) | 0.19472883 |
| kappa | (2/3) integral_0^infinity rho(x)^2 dx | 0.2030499037 |
| v | Monotone block-variance series with explicit geometric tail | 0.0033489307 |

Here rho is the density of sum_{j>=0} Exp(2^j). The q-series and integral
are analytic representations, not elementary closed forms. Directed rounding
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
[Floyd uniformity statement](heapify-uniformity.md) does identify the output
law of standard Floyd construction with our sampling law, but I remains a
different statistic from construction cost.

The exact finite formulas and certificates are reproducible. The asymptotic
proofs are research-draft arguments with internal checks and reported external
review, not peer-reviewed published theorems. The current scope of the prior-art
comparison is recorded in [novelty assessment](novelty-assessment.md).
