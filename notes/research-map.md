# Research map and claim boundaries

This is the navigation and scope guide for the repository. Research directions
are conceptual tracks within one cumulative Git `main` branch. Commits record
reviewable changes to proofs, scripts and evidence; they are not separate
mathematical assumptions. A result becomes part of the working record after
its checks pass. That does not establish independent review or novelty.

## Layout

- `paper/`: the heap-inversion paper and its source. The sumset sorting
  explorations are not claims in this paper.
- `notes/`: proofs, scope statements, literature comparisons and historical
  arguments. The entry points below identify the current conclusions.
- Root Python scripts: executable calculations and checks. They remain at
  their existing paths because imports and reproduction commands use them.
- `results/`: generated exact data, certificates and labeled diagnostics.
  A numerical experiment does not upgrade a conjecture to a theorem.
- `README.md`: repository entry point and reproduction commands.

## Tracks

| Track | Object and assumptions | Current conclusion | Entry point |
|---|---|---|---|
| Heap enumeration and symmetry | Distinct ranks on fixed rooted shapes | Counts and symmetry actions; restricted swaps are not the full heap count | [Definitions](definitions-and-recurrence.md) |
| Random heap inversions | Uniform valid labelings, primarily perfect binary trees | Refined mean, variance limit, CLT, weighted extensions and certified constants | [Parameter status](parameter-status.md), [block limit](variance-limit.md) |
| Heap finite-size refinements | Same random heap model | Second-order variance decomposition; limiting correction remains open | [Second order](second-order-decomposition.md) |
| X+Y selection | Arbitrary numeric arrays; unordered smallest k sums | Known optimal O(n+k) baseline; heap automorphisms do not improve the tested traversal | [Selection investigation](xy-investigation.md) |
| X+Y rank prediction | Independent iid axes; known population laws; uniform case permits cheap batch evaluation | Corrected CDF error O(1/n) in expected supremum; uniform rank error Theta(n); additive predictor MSE optimum | [Projection](sumset-projection.md) |
| Random-input full X+Y sorting | Independent bounded-density inputs, bounded support, unit-cost floor and indexing | Expected O(n^2) full sorting by classical ordered buckets; dependence explicitly handled | [Bucket repair](sumset-bucket-repair.md) |
| Arbitrary-real full X+Y sorting | Sorted arbitrary real axes; comparison/arithmetic model without free floor | Quadratic sorting remains unestablished; explicit supplied-threshold classification tradeoff | [Comparison buckets](sumset-comparison-buckets.md) |
| Certified structured X+Y sorting | Exact arbitrary axes passing charged range/gap tests; comparison/arithmetic model | Quadratic full sorting on certified classes, including an inferred oblique direction; charged fallback; fixed finite palettes cannot ensure long batches | [Run certificates](sumset-run-certificates.md), [adaptive directions](sumset-adaptive-directions.md) |
| One arithmetic X+Y axis | Arbitrary exact X; sorted Y is an arithmetic progression; no real floor | Deterministic O(n^2) full sorting, with charged quotient searches and reusable remainder order | [One progression](sumset-one-progression.md) |
| Arithmetic-piece X+Y sorting | Arbitrary X; r verified disjoint progression pieces of Y; no real floor | O(n^2 log(r+1)) including discovery for two implemented cover schemes and all merging; constant-period sorted gap patterns give quadratic sorting | [Progression covers](sumset-progression-cover.md) |
| Perturbed progression order | Supplied reference step; exact real comparisons | Margin certificate for unchanged order; tiny errors may cause cubic pair reversals or force ceil(n/2) exact pieces | [Stability and obstructions](sumset-progression-stability.md) |
| Monotone-gap X+Y sorting | Arbitrary X; convex or concave sorted Y; no real floor | O(n^2 log(W+1)), where W=1+ceil(chord-error oscillation/endpoint step); bounded W gives quadratic full sorting even without long exact pieces | [Nonperiodic shared order](sumset-monotone-gaps.md) |

## Dependency and separation

Heap enumeration motivates the random heap statistic. Its clock construction
supports heap mean and variance calculations. None of those theorems implies
an algorithm for sorting Cartesian sums.

The heap/LOH discussion motivated a separate X+Y investigation. Selection
and full sorting have different outputs, so their complexity statements must
be read separately. An unordered top-k result is not a full-sorting result.

Within the full-sorting exploration, rank certificates give a sufficient
repair method. Two-sample projection studies the accuracy of a particular
statistical predictor. Ordered value buckets supply a different sufficient
method, controlled by local occupancy. The projection residual therefore
does not impose a runtime lower bound on bucket sorting. Comparison-only
bucket construction asks whether the stronger model's advantages can be
replaced by efficient comparisons and additive identities; this is open here.

## Cross-track consistency audit

| Apparent conflict | Resolution |
|---|---|
| “No heap-statistic algorithmic application” versus “quadratic sumset sorting” | The bucket algorithm does not use the heap statistic and has additional input/model assumptions. |
| “Full sorting remains open” versus “expected quadratic full sorting” | The first concerns arbitrary reals in the comparison model; the second concerns a random bounded-density model with floor. |
| “Quadratic certified sorting” versus “no general quadratic algorithm” | The deterministic certificate is sufficient and can fail. Its fallback retains an O(n^2 log n) upper bound. |
| “Tiny errors cause cubic reversals” versus “periodic errors sort quadratically” | The cubic count obstructs processing each pair reversal or adjacent swap; an arithmetic-piece algorithm avoids that work. |
| “Small perturbation” versus “small exact arithmetic cover” | These are different properties: a tiny quadratic perturbation can have no three-term arithmetic subsequence. |
| “Linear exact-cover count” versus “quadratic sorting of smooth perturbations” | Monotone-gap repair uses evolving shared order and bounded overlap, so it does not need a small exact cover. |
| “Quadratic within-level repair” versus “logarithmic full-sorting overhead” | Global merging costs O(n^2 log(W+1)); broad curvature can make W linear in n. |
| “Order-n rank residual” versus “linear repair in N=n^2” | Global rank displacement and local bucket occupancy are different measures. Only the generic rank-repair upper bound retains the logarithm. |
| “Additive predictors are optimal” versus “better algorithms may exist” | Optimality is for fixed-threshold MSE within predictors A(X)+B(Y)+constant, not all sorting algorithms. |
| “CDF convergence” versus “heap Kolmogorov CLT rate” | The former concerns numerical Cartesian sums, the latter the law of a heap-inversion count. |
| “Historical weaker proof” versus “sharp current theorem” | Historical notes remain labeled; the current theorem and entry point determine the strongest claim. |
| “Proof checked by scripts” versus “novel published result” | Exact checks support implementations and finite identities; independent proof review and prior-art assessment remain separate. |

The audit above checks claim boundaries across the directions. It is not an
independent re-verification of every proof in the repository.

## Contribution status

Classical counting, projection, generic error-sensitive sorting and bucket
sorting are background. The heap-specific refinements remain candidates for
a contribution subject to prior-art and independent review. The sumset notes
currently supply explicit derivations, implementations and limitations, with
no established improved arbitrary-input algorithm or priority claim.

When extending a track, state its input law, computation model, output
requirement, cost of preprocessing, and whether its conclusion is proved,
conditional or experimental. If a later result changes a conclusion, update
the entry note and this guide in the same commit. Keep historical accounts
labeled rather than silently allowing their earlier wording to govern current
claims. Semantic contradictions should be corrected in prose; they cannot be
reliably caught by a script searching for asymptotic notation.

## Structured-repair continuation

[The complete sampled-threshold pipeline](sumset-structured-repair.md) supplies
its own thresholds and charges classification and repair. Exact indexed-gap
queries identify unique pairs of sum entries, so they cannot be reused across
disjoint buckets. An arithmetic-progression catalog demonstrates numerical
comparison savings while leaving merge decisions in place.

[Whole-run certificates](sumset-run-certificates.md) now charge the discovery
and emission of complete stretches. Row merging costs O(n^2+rho log(n+1)),
where rho counts row stretches in the sorted output. Cheap row/column and
antidiagonal certificates give quadratic full sorting on a restricted
deterministic class without floor or random-input assumptions. A separate
construction forces n^2-O(n) batches for every fixed finite palette of
straight-line directions, even with adaptive mixing.

[An inferred oblique direction](sumset-adaptive-directions.md) now escapes
that fixed-palette obstruction on its explicit input family. The direction
search and certificate cost at most O(n^2); accepted inputs sort in O(n^2),
and failed certificates use the charged row fallback. A distinct-sum family
with a noninteger gap ratio still fails this candidate rule.

[Reusable remainder order](sumset-one-progression.md) now gives O(n^2) full
sorting when one axis is an arithmetic progression and the other is arbitrary.
This resolves all two-progression examples here, including the oblique-rule
failure, by a different algorithm. Discovery, active-set maintenance and
emission are all charged.

[Progression covers](sumset-progression-cover.md) give a full
O(n^2 log(r+1)) bound, including generation and merging, for r verified pieces.
The automatic algorithm finds contiguous pieces and a periodic-gap cover in
linear time after sorting, then chooses fewer pieces. A constant number of
pieces gives quadratic sorting. [Stability](sumset-progression-stability.md)
adds a supplied-step margin certificate and two explicit obstructions: tiny
alternating errors cause cubic pair reversals but need only two pieces;
tiny smooth quadratic errors force ceil(n/2) exact pieces in every cover.
[Monotone-gap repair](sumset-monotone-gaps.md) now resolves that tiny smooth
family for arbitrary X in O(n^2). It applies the classical bounded-inversions
row-sorting method of Kravets–Park to changing reference levels, then bounds
their merge by the normalized chord error W. The full bound is
O(n^2 log(W+1)), with discovery and maintenance included; broad convexity
alone does not remove the logarithm. The remaining targets are merging many
overlapping levels using additive structure, and representing nonmonotone
perturbations without processing each reversal. General quadratic full
sorting is still unestablished here.
