# Cross-level inversions in random heaps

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

## Repair and extremal investigations

The [arbitrary-swap study](notes/arbitrary-swap-repair.md) gives exact repair
statistics through 63 nodes and distinguishes pair inversions from minimum
arbitrary-swap distance. The [maximum-inversion note](notes/maximum-inversions.md)
proves an exact extremal formula for every complete binary size. The
[repair-limit draft](notes/repair-limit.md) derives a law of large numbers for
minimum arbitrary-swap repair using an explicit level-transport matrix and
finite cycle linear programs. These new arguments require independent review;
novelty is not established, and the LP numerical outputs are not certified. The
[solver-free certificate](notes/repair-certificate.md) subsequently encloses the
actual swap coefficient as 0.174300579922 < s < 0.174300579981 using exact
interval arithmetic and explicit cycle witnesses.

The [closed-form status note](notes/closed-form-status.md) distinguishes the
full generating-function recurrence from explicit formulas for its moments.
It also derives nonrecursive node-rank distributions and level-misplacement means.
The [compact mean reduction](notes/compact-mean.md) collapses c to one positive
q-series and the exact finite mean to a double sum, using q-Chu–Vandermonde.
Its outer tail is asymptotic to (kappa/8)*4^(-K).

Additional checks (the first five use only the standard library):

```sh
python3 arbitrary_swaps.py --max-height 5 --output results/arbitrary-swaps.json
python3 maximum_inversions.py --verify
python3 repair_certificate.py --verify
python3 closed_forms.py --verify
python3 compact_mean.py --verify
# Optional numerical exploration: requires NumPy and SciPy.
python3 repair_limit.py --verify
```

## New repair proof audit

Start with the [repair proof status and review obligations](notes/repair-proof-status.md).
The new [localization proof](notes/repair-localization.md) establishes a finite
optimal-swap correction and bounded expected overhead for a specified linear-time
repair algorithm. These working proofs await independent review.

The [transport-sign proof](notes/transport-sign.md) establishes s=delta using
analytic bounds and 20 certified inequalities. This new argument is not yet
independently reviewed. The [downward-mover expansion](notes/downward-expansion.md)
adds the logarithmic correction and an explicit convergent constant series.
Reproduce with:

```sh
python3 transport_sign.py --verify
python3 downward_expansion.py --verify
python3 linear_repair.py --verify
python3 repair_localization.py --verify
```

## Status

These are research notes prepared with AI assistance. The arguments require
independent review; a bounded literature search has not established novelty.
Classical counts, weighted-inversion terminology, and adjacent-swap facts are
background. Existing BMC theory covers additive Gaussianity. The candidate
contribution is the heap-specific reduction, logarithmic mean correction,
full signed-weight positivity, and explicit certified coefficients. There is no claim
of a new general X+Y algorithm or a demonstrated application of these asymptotics.
