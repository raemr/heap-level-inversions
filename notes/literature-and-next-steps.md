# Research questions and reading map

The [novelty assessment](novelty-assessment.md) contains the claim-by-claim
verdict and the limits of the source review. The central candidate contribution
is the asymptotic law of a specific depth-weighted inversion statistic under
uniform valid heap labels.

## Current mathematical status

The mean has an explicit q-series and a certified enclosure. The cubic variance
order follows from joint-density resampling and leaf projections. The new
[block limit theorem](variance-limit.md) derives Var(I)/n^3 -> v>0 and a normal
limit centered at cn^2. Its crucial uniform approximation is
newly written and needs separate review; exact checks validate its coefficient
calculation, not that analytic step.

Exact finite variances through n=511 and uniform samples through n=16,383
illustrate the separately proved cubic order. Increasing sample size is not
needed to establish the order or replace the block proof.

## Prioritized next questions

1. Obtain independent review of the block approximation. The internal
   [audit](block-proof-audit.md) checks dependencies and supplies a uniform
   explicit error constant, but is not an external review.
2. Prove a finite-size variance expansion. The [exact data](finite-size-variance.md)
   now reach n=511 and suggest
   Var(I)/n^3=v-O(1/n); the block theorem does not prove that rate or coefficient.
   The new [exact decomposition](second-order-decomposition.md) isolates
   the quadratic residual and its mixed covariance, now computed separately
   through n=511. Convergence of their combined normalization remains unproved.
3. Determine a rate of Gaussian approximation. The current proof takes h to
   infinity before K and gives no optimized finite-n distributional error.
4. Investigate incomplete last levels and dependence on their fill fraction.
   The fluctuation theorem is for perfect binary trees only. The
   [b-ary mean extension](branching-factor.md) does not automatically extend it.
5. Review the new [bounded-height-weight theorem](weighted-limit.md): fixed
   bounded arrays now have joint Gaussian limits, with strict positivity for
   nonnegative nonzero arrays. Unbounded weights and h-dependent arrays remain
   outside the theorem.
6. Compare the precise law and theorem with weighted linear-extension literature
   and any applicable multivariate forest formula. Further simplification of
   the q-series is optional; an elementary closed form is not required.

Three earlier targets are now resolved in the notes: the block variance series
has a [4^{-K} remainder bound](variance-tail.md), the variance coefficient has
[a narrow certificate](variance-certificate.md), and the
[mean refinement](mean-correction.md) establishes
E[I]=cn^2-beta*n+O((log n)^2), which justifies centering the CLT at cn^2.

## Closest reading

- Levin, Pudwell, Riehl and Sandberg (2016),
  [Pattern avoidance in k-ary heaps](https://ajc.maths.uq.edu.au/pdf/64/ajc_v64_p120.pdf),
  and [Defant (2019)](https://arxiv.org/html/1905.02309v3): BFS heap permutations.
- [Degenhardt-Milne (2000)](https://doi.org/10.1006/jcta.1999.3019) and the
  [1996 dissertation](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1487941504293867&disposition=inline):
  weighted inversions and transformations of that class.
- [Björner-Wachs (1989)](https://doi.org/10.1016/0097-3165(89)90028-9),
  [Hivert-Reiner](https://www.lri.fr/~hivert/PAPER/qthook.pdf), and
  [Billey-Swanson](https://arxiv.org/html/2010.12701v2): nearby forest enumerators
  and limit laws; their direct q-hook distribution differs from ours.
- [Hoeffding (1948)](https://doi.org/10.1214/aoms/1177730196): classical
  U-statistic projections used after the block approximation.

## X+Y outcome

The [completed investigation](xy-investigation.md) implements four known methods,
checks correctness, records timings, and proves that rooted subtree symmetries
preserve abstract best-first product-heap work (with the stated tie convention).
There is no resulting speedup. Serang's LOH method already achieves O(n+k) for
arbitrary arrays, and optimal prepared-heap selection already exists.

Ranks alone also fail to specify the ordering of sums: X=(0,2), Y=(0,3) and
X=(0,100), Y=(0,3) have the same input ranks and I=0, but different index pairs
supply their second-smallest sums. A future algorithmic direction needs an
additional question involving numeric gaps or a particular cost model. It
should not be advertised as a consequence of the present statistic.
