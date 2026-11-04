# Literature and remaining questions

The expanded [novelty assessment](novelty-assessment.md) distinguishes known
frameworks from the narrower candidate contribution. It adds Degenhardt-Milne
on weighted inversions and Billey-Swanson on forest q-hook limit laws.

Bounded literature review, 2026-11-04. Absence of an exact match in these searches
does not establish novelty. The new-to-this-notebook limiting-mean proof needs
external mathematical review and a fuller prior-art check.

## Closest sources

1. Pennington, Kreitzberg, Lucke and Serang, *Optimal construction of a
   layer-ordered heap* (2020), [arXiv:2007.13356](https://arxiv.org/html/2007.13356v2).
   Section 2.1.2 explicitly uses product(l_d!) and log(n!/product(l_d!)) for
   comparison lower bounds. That count is established, not a new contribution.
2. Hivert and Reiner, *A multivariate inv hook formula for forests*,
   [author PDF](https://www.lri.fr/~hivert/PAPER/qthook.pdf).
   The introduction states the Björner-Wachs inversion q-hook formula for
   recursively labeled forests. It counts ordinary inversions in linear
   extensions. Our depth statistic discards same-level comparisons; the direct
   hook-product formula has not been justified for it. Whether a multivariate
   specialization already subsumes this statistic needs investigation.
3. Cai et al., *Inversions in Split Trees and Conditional Galton-Watson Trees*
   (AofA 2018), [paper](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.AofA.2018.15).
   Counts ancestor-descendant inversions under arbitrary uniform labels.
   Those inversions are identically zero in a min-heap. Our probability space
   is uniform valid heaps and our contributions are incomparable vertices.
4. Hu, van Melkebeek and Morgan, *Lower Bound Techniques in the Comparison-Query
   Model and Inversion Minimization on Trees* (2024 revision),
   [ECCC TR22-158](https://eccc.weizmann.ac.il/report/2022/158/).
   Optimizes left-to-right leaf inversions by ordering subtrees. Our statistic
   is invariant under subtree swaps, so that is a different optimization task.
5. Serang, *Optimally selecting the top k values from X+Y with layer-ordered
   heaps*, [arXiv:2001.11607](https://arxiv.org/abs/2001.11607).
   This is the algorithmic motivation, not evidence that our statistic improves
   its selection algorithm.

## X+Y limitation

The [implemented investigation](xy-investigation.md) now includes four
correctness-checked baselines, timings, and a product-tree isomorphism argument
showing invariance of best-first operation counts under subtree symmetries.

An LOH layer product L_u+M_v has min=min(L_u)+min(M_v) and
max=max(L_u)+max(M_v). Permuting within a layer preserves the product multiset
and both bounds. Therefore subtree symmetries alone do not yield less candidate
work. Relative ranks also do not determine the ordering of sums: X=(0,2),
Y=(0,3) and X=(0,100),Y=(0,3) have identical input ranks and zero cross-level
inversions, but their second-smallest sums come from different index pairs.
Any useful runtime prediction needs an explicit algorithm and assumptions about
numeric gaps, distribution, or stronger summaries. No speedup is claimed.

## Next targets

- Identify the exact relationship to weighted linear-extension enumerators.
- Simplify the explicit q-series in [mean-q-series.md](mean-q-series.md).
  A directed-rounding calculation now certifies c to a narrow enclosure.
- Determine whether Var(I)/n^3 converges and establish a fluctuation law.
  [The sharp variance note](sharp-variance-order.md) now proves Theta(n^3)
  for perfect binary trees, subject to independent review.
- Extend the perfect-tree results to partially filled levels. The perfect
  b-ary extension and large-branching limit are now derived in
  [branching-factor.md](branching-factor.md). Incomplete last levels may depend
  on the fill fraction; do not assume the perfect-tree constant extends unchanged.
- The consecutive-rank swap model now has exact distance I; see
  [depth-words-and-conversion.md](depth-words-and-conversion.md). Investigate a
  different operation model only if it captures a useful algorithm. I is not
  the minimum arbitrary-swap count or a comparison lower bound.

## Follow-up prior-art check

The new conversion note expresses I as the ordinary inversion count of the
depth word of a linear extension. The associated word multiplicities matter:
uniform heaps do not induce uniform feasible depth words. Adjacent-swap
distance and graphs of linear extensions are established literature; the
distance interpretation is an application of those facts, not a new claim.

Reading Hivert-Reiner's introduction and main theorem more closely confirms
that its multivariate weights are rational functions with a recursively
labelled-forest hypothesis, not arbitrary independent weights for every pair.
The straightforward breadth-first relabelling fails the subtree-interval
hypothesis. This is a specific obstacle to direct use, not a proof that our
distribution or limiting results are absent elsewhere. Targeted searches for
cross-level, depth, and heap inversion statistics did not establish an exact
match; the novelty question remains open.

## Evidence and status

Proved in these notes: exact recurrence, symmetry divisibility, uniform-clock
representation, existence and series for the limiting mean, truncation bound,
Theta(n^3) variance order for perfect binary trees and convergence of I/n^2 to c, the perfect
b-ary analogues, and b^2 c_b -> 1/2 in the subsequent large-b limit. Also proved
as a corollary of standard adjacent-swap facts: exact consecutive-rank swap
distance I to the set of LOHs.
Computed: exact small distributions and moments, finite-race numerical values.
Exact binary variances now reach n=255. Reproducible uniform-heap samples reach
n=16,383 and illustrate the separately proved n^3 variance scale; see
[variance-experiments.md](variance-experiments.md).
An explicit q-series/product representation for c and exact four-path covariance
checks are now available. Still open: reduction to a simpler named constant,
convergence of Var(I)/n^3, normality, and an improved X+Y algorithm.
