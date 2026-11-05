# Cross-level inversions in random heaps

Start with the [research map and claim boundaries](notes/research-map.md) for
the separate heap, selection, rank-prediction and full-sorting tracks. The
expected quadratic bucket result assumes random inputs and unit-cost floor;
arbitrary-real comparison-model full sorting remains open in this project.

A min-heap orders ancestors before descendants but leaves much of its rank
order unspecified. This project studies the remaining disorder *between tree
levels*, under uniform valid labeling of a fixed tree. For distinct labels,

$$I(A)=\#\{(u,v):\operatorname{depth}(u)<\operatorname{depth}(v),\ A(u)>A(v)\}.$$

Equivalently, I is the inversion count of the breadth-first reading permutation
minus all within-level inversions. Ignoring within-level order makes I invariant
under tree automorphisms. Its zero set is exactly the level-ordered heaps.

The mathematical question is how much disagreement remains between depth order
and a uniformly chosen ancestor-respecting label order. This is a probabilistic
combinatorics question; no algorithmic application is established.

Standard Floyd bottom-up construction on a uniform random permutation produces
this uniform heap law. Thus I also measures the output's residual depth disorder.
See the [uniformity proof](notes/heapify-uniformity.md).

Read the [self-contained paper draft](paper/heap-inversions.pdf)
([LaTeX source](paper/heap-inversions.tex)).

## Main results

For perfect binary trees with n=2^{h+1}-1:

- E[I]=cn^2-beta*n+kappa*log_2(n)+O(1), with explicit coefficients;
  kappa=(2/3)*integral rho^2 is approximately 0.2030499037 and simplifies
  to a single q-Pochhammer product ratio.
- A product expansion gives a q-series for c and a certified numerical enclosure.
- Var(I)=Theta(n^3), by joint-density resampling and leaf projections.
- A block-approximation proof gives Var(I)/n^3 -> v>0 and a CLT
  for (I-cn^2)/n^{3/2}. A recursive interval calculation certifies
  0.003348930699892714 < v < 0.003348930699892715.
- For each fixed nonzero bounded weight array, the block estimates give a
  nonoptimal Kolmogorov error O_w(n^(-1/9)(log n)^(4/9)).
- I/n^2 tends to c in L2 and in probability.

The exact distribution recurrence provides checks on these calculations.
The b-ary extension, including b^2 c_b -> 1/2, is a secondary result.
The additive Gaussian step is covered by an existing bifurcating Markov chain
theorem after an explicit embedding. The heap-specific pair-to-additive
reduction and refinements are the narrower candidates for a contribution.
A sharp finite-size variance expansion and extensions to incomplete trees remain open.

A bounded-weight extension gives joint Gaussian limits for finitely many
height-weighted counts. Every nonzero bounded real array has positive limiting
variance, including signed arrays; the joint limit is nonsingular exactly
when the arrays are linearly independent. See the [weighted theorem](notes/weighted-limit.md) for its scope.

The [research history](notes/research-origin.md) records the initiating questions,
branching investigations, classical connections, and later corrections.

## Read the arguments

| Topic | Note |
|---|---|
| Definitions, counting recurrence, symmetry groups | [Definitions](notes/definitions-and-recurrence.md) |
| Exact formulas and the scope of the mean refinement | [Parameter status](notes/parameter-status.md) |
| Floyd construction and uniform sampling | [Equal-fiber proof](notes/heapify-uniformity.md) |
| Mean limit and exponential clocks | [Mean](notes/limiting-mean.md) |
| Product formula and certified constant | [q-series](notes/mean-q-series.md) |
| Logarithmic mean correction | [Sharp mean](notes/logarithmic-mean.md) |
| Single-product form of the logarithmic coefficient | [kappa product](notes/kappa-product.md) |
| Positivity for signed weights | [Strict positivity](notes/signed-positivity.md) |
| Linear mean correction and CLT centering | [Mean correction](notes/mean-correction.md) |
| Matching cubic variance bounds | [Variance](notes/sharp-variance-order.md) |
| Variance limit, coefficient formula and CLT | [Block limit theorem](notes/variance-limit.md) |
| Quantitative Gaussian approximation | [Nonoptimal rate](notes/quantitative-clt.md) |
| Existing branching CLTs and an exact embedding | [BMC comparison](notes/branching-literature.md) |
| Bounded weights and joint limits | [Weighted theorem](notes/weighted-limit.md) |
| Geometric block-tail bound | [Variance tail](notes/variance-tail.md) |
| Exact quadratic residual and mixed covariance | [Second-order decomposition](notes/second-order-decomposition.md) |
| Mixed covariance using only height indices | [Compressed calculation](notes/mixed-covariance-compression.md) |
| Finite-size variance evidence | [Exact finite-size data](notes/finite-size-variance.md) |
| Certified variance coefficient | [Interval certificate](notes/variance-certificate.md) |
| Block proof dependency checks | [Proof audit](notes/block-proof-audit.md) |
| Independent joint-probability checks | [Covariance races](notes/covariance-races.md) |
| Branching-factor extension | [b-ary trees](notes/branching-factor.md) |
| Finite variance data and sampling | [Experiments](notes/variance-experiments.md) |
| Open problems and literature | [Research questions](notes/literature-and-next-steps.md) |
| Historical weaker variance proof | [Original concentration argument](notes/concentration.md) |
| Prior art and candidate contribution | [Novelty assessment](notes/novelty-assessment.md) |
| X+Y baselines and the symmetry obstruction | [X+Y investigation](notes/xy-investigation.md) |
| Full sumset sorting: rank repair and a restricted sketch obstruction | [Rank certificates](notes/sumset-rank-certificates.md) |
| Random-input sumsets: uniform rank-error bounds and quadratic prediction | [Two-sample projection](notes/sumset-projection.md) |
| Expected quadratic full sorting with bounded densities and floor | [Ordered bucket repair](notes/sumset-bucket-repair.md) |
| Arbitrary-real sorting: charged threshold construction and classification | [Comparison-only buckets](notes/sumset-comparison-buckets.md) |
| End-to-end sampled buckets and limits of exact comparison reuse | [Structured repair](notes/sumset-structured-repair.md) |
| Whole-run merging, quadratic certified classes and a fixed-direction obstruction | [Run certificates](notes/sumset-run-certificates.md) |
| Charged inference of an oblique direction, with exact success and failure families | [Adaptive directions](notes/sumset-adaptive-directions.md) |
| Arbitrary X plus one arithmetic progression in quadratic total time | [Reusable remainder order](notes/sumset-one-progression.md) |
| Full sorting in O(n^2 log(r+1)) for r discovered arithmetic pieces | [Progression covers](notes/sumset-progression-cover.md) |
| Perturbation margins, cubic pair reversals and exact-cover limitations | [Stability and obstructions](notes/sumset-progression-stability.md) |
| Monotone-gap repair in O(n^2 log(W+1)); quadratic for bounded chord error in step units | [Nonperiodic shared order](notes/sumset-monotone-gaps.md) |

## Reproduce

Python 3.10+; standard library only. Use `python3` from the repository root.

```sh
python3 heap_level_inversions.py --verify
python3 heapify_uniformity.py
python3 limit_constant.py --verify
python3 perfect_ary.py --verify
python3 rank_swaps.py --verify
python3 sharp_variance.py --verify
python3 concentration.py --verify
python3 sample_inversions.py --verify --heights 7 --trials 2
python3 mean_products.py --verify
python3 mean_correction.py --verify
python3 logarithmic_mean.py --verify
python3 kappa_product.py --verify
python3 inversion_conventions.py
python3 covariance_races.py --verify --nodes 5 7 15 31
python3 variance_limit.py --verify
python3 variance_certificate.py --verify
python3 finite_size_variance.py --verify
python3 weighted_inversions.py --verify
python3 variance_residual.py --verify --heights 2 3
python3 mixed_covariance.py --verify
python3 xy_selection.py --verify
python3 sumset_ranks.py --verify
python3 sumset_projection.py --verify
python3 sumset_buckets.py
python3 sumset_partition.py
python3 sumset_repair.py
python3 sumset_runs.py
python3 sumset_adaptive_runs.py
python3 sumset_one_progression.py
python3 sumset_progression_cover.py
python3 sumset_progression_stability.py
python3 sumset_monotone_gaps.py
python3 validate_artifacts.py
```

The sampler command above runs its exact verification and a short smoke run.
The full recorded sampling experiment is reproduced with
`python3 sample_inversions.py --verify` using its default sizes and trial count.
The adjacent-swap note is deliberately linked only from the definitions note.

The distribution checks include brute force through eight nodes and independent
counting identities through 31. The swap-distance check uses a separate graph
search through eight nodes. Exact means through 32,767 nodes and variances through 511 nodes are stored
in `results/`. The 511-node variance
agrees exactly between the frontier and marked-path-orbit calculations. Historical Monte Carlo runs through 16,383 nodes are retained
as diagnostics; they add no evidence needed for the analytic proofs.

## Status

These are research notes prepared with AI assistance. The arguments require
independent review; a bounded literature search has not established novelty.
Classical counts, weighted-inversion terminology, and adjacent-swap facts are
background. Existing BMC theory covers additive Gaussianity. The candidate
contribution is the heap-specific reduction, logarithmic mean correction,
full signed-weight positivity, and explicit certified coefficients. There is no claim
of a new general X+Y algorithm or a demonstrated application of these asymptotics.
