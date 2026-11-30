# Research questions and reading map

The [novelty assessment](novelty-assessment.md) contains the claim-by-claim
verdict and the limits of the source review. The central candidate contribution
is the asymptotic law of a specific depth-weighted inversion statistic under
uniform valid heap labels.

## Current mathematical status

The unit-weight mean is now
E[I]=cn^2-beta*n+kappa*log_2(n)+O(1), with kappa>0 explicitly certified.
The bounded-weight remainder is O(log n). The variance limit and joint CLTs
hold for fixed bounded real arrays; limiting variance is positive exactly
when the array is nonzero. The block estimates also yield a nonoptimal
O_w(n^(-1/9)(log n)^(4/9)) Kolmogorov rate.

The [BMC comparison](branching-literature.md) gives an explicit application of
an existing additive CLT, after the heap-specific L2 linearization. This
narrows the novelty claim. Exact means through 32,767 nodes, variances through
511 nodes, and independent coefficient calculations check implementations;
they do not replace the proofs. Historical samples are only diagnostics.

## Prioritized next questions

1. Obtain specialist review of the heap-specific reduction, logarithmic mean
   coefficient, and full signed-weight positivity, and compare those precise
   claims against prior branching U-statistic and linear-extension results.
2. Prove a finite-size variance expansion. The [exact data](finite-size-variance.md)
   suggest Var(I)/n^3=v-O(1/n). The [exact decomposition](second-order-decomposition.md)
   isolates the quadratic residual and mixed covariance through n=511, but
   convergence of their combined normalization remains unproved. A new
   [height-index calculation](mixed-covariance-compression.md) extends the mixed
   term a_h through h=32 without enumerating vertices. A four-token race
   (2026-11-30) now gives the full variance through h=64 and a_h, b_h
   through h=40; gamma is extrapolated, not proved. The remaining analytic
   step is the root-level increment in the finite-size note, section 6.
3. Improve the [quantitative Gaussian rate](quantitative-clt.md). A rate is
   now proved; an n^(-1/2) rate remains open. Skewness observations alone do
   not imply a Kolmogorov-distance bound.
4. Certify the mean constant term. Convergence of the remainder after
   subtracting the logarithmic term is now proved (author proof, awaiting
   review) in the [constant-term note](mean-constant-conjecture.md), with
   C~-0.14443069650012810561 as numerical evidence. Open: an explicit bound
   on |d_K-d| (which would certify C) and the observed rate
   d_K-d~((integral rho^2)/28)K2^-K. The remainder before subtracting the
   logarithm diverges; do not conflate those two statements.
5. Incomplete last levels: the [incomplete-tree note](incomplete-trees.md)
   proves E[I]=F(alpha)n^2+O(n log^2 n) with F nonconstant and periodic in
   log2(n+1), and records a Theta(n log n) digital second-order term, a
   conjectured variance limit V(alpha) and CLT with exact and Monte Carlo
   evidence. Open: the two-type block proof, positivity of V, and the
   digital second-order law. Unbounded and h-dependent weight arrays remain
   uninvestigated.

Resolved targets include the [4^(-K) block tail](variance-tail.md), the
[variance certificate](variance-certificate.md), the [logarithmic mean](logarithmic-mean.md),
and [positivity for every nonzero real array](signed-positivity.md).

## Closest reading

- [Panholzer--Seitz (2012)](https://doi.org/10.1007/s00026-012-0164-3)
  and [Cai et al. (2019)](https://doi.org/10.1017/S0963548318000512):
  classical *ancestor--descendant* tree inversions under unrestricted labels;
  see the [direct theorem comparison](tree-inversion-comparison.md) explaining
  why their results do not directly provide our conditional cross-level law.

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

- [Bitseki Penda-Delmas](https://arxiv.org/pdf/2012.04741), Theorem 3.1,
  and [Guyon](https://arxiv.org/pdf/0710.5434): BMC additive limits; see the
  [hypothesis check and branching literature](branching-literature.md).

## X+Y outcome

The completed selection comparison implements four known methods,
checks correctness, records timings, and proves that rooted subtree symmetries
preserve abstract best-first product-heap work (with the stated tie convention).
There is no resulting speedup. Serang's LOH method already achieves O(n+k) for
arbitrary arrays, and optimal prepared-heap selection already exists.

Ranks alone also fail to specify the ordering of sums: X=(0,2), Y=(0,3) and
X=(0,100), Y=(0,3) have the same input ranks and I=0, but different index pairs
supply their second-smallest sums. A future algorithmic direction needs an
additional question involving numeric gaps or a particular cost model. It
should not be advertised as a consequence of the present statistic.
