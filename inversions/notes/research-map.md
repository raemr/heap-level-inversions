# Heap research map

The heap paper and the separate [X+Y exploration](../../xy/README.md) are independent research tracks.

## Entry points

| Question | Current status | Note |
|---|---|---|
| Counting and symmetry on fixed rooted shapes | Classical recurrences and symmetry actions | [Definitions](definitions-and-recurrence.md) |
| Uniform random heap law | Refined mean, cubic variance, CLT and bounded-weight extensions | [Parameter status](parameter-status.md), [block limit](variance-limit.md) |
| Complete trees with partial last level | Periodic leading mean F(alpha) proved (unreviewed); second order, variance limit and CLT conjectured | [Incomplete trees](incomplete-trees.md) |
| Finite-size refinements | Exact decomposition; variance certified to h=64; second-order coefficient extrapolated, unproved | [Second order](second-order-decomposition.md), [finite-size data](finite-size-variance.md) |
| Attribution and significance | Heap-specific refinements are candidates subject to review | [Novelty assessment](novelty-assessment.md) |
| Independent reviews | Each pass is pinned to a commit | [Review index](../../notes/adversarial-review/README.md) |

## Proof and evidence boundaries

`paper/` contains the consolidated manuscript. Heap notes in this directory
explain the proof dependencies; root Python modules and `results/` hold their
computations. Exact finite checks support formulas and implementations, but
do not replace proofs or establish novelty. Certified constants require both
interval arithmetic and a proved tail bound. Monte Carlo evidence remains
labelled as such. Historical weaker arguments do not supersede the current
sharp statements.

A bounded literature search does not establish priority. Existing branching
Markov-chain theory supplies the additive Gaussian step; the heap-specific
reduction and refinements remain the narrower contribution candidates.
