# X+Y selection and full sorting

Status: restricted algorithms and obstructions; no improved general
arbitrary-real full-sorting algorithm is established here.

This track is independent of the heap paper. All results specify the output,
input assumptions, arithmetic model and preprocessing cost. An unordered top-k
result does not sort the full Cartesian product. Counterexamples to a repair
representation are not lower bounds on all algorithms.

**Models.** Deterministic bounds below use exact real arithmetic/comparisons
and bounded integer indexing. The lattice and drift bounds additionally use
stable radix/counting passes on certified polynomial-size integer keys. They
are not algorithms restricted to comparisons of original sum keys, and do
not assume constant-time floor on arbitrary real values. The random-bucket
row explicitly uses a different, stronger floor model. Real representation
bit costs are separate; the new bounded-relation routine explicitly charges
its multiword integer arithmetic instead of assuming it is constant time.
The integer/real split is compatible with the standard real RAM in
[Fischer, Section 2](https://arxiv.org/html/2410.21953v1); it is not an
assumption of arbitrary real-to-word conversion.

| Question | Status | Argument |
|---|---|---|
| Can methods from drop #378/#130/#107/#148 remove global work? | Weighted multilinear rank interface and precise transfer limits; no faster sorter | [Iterative transfer tests](notes/drop-methods-transfer.md) |
| Does OpenAI #138 alias extraction give full sorting? | Integer exclusion primitive transfers; all-target explicit alias lists need at least N²/P−N records. No sorting improvement | [Transfer proof and obstruction](notes/subset-sum-transfer.md) |
| Does heap symmetry improve selection? | Closed negative for the tested abstract best-first work; classical O(n+k) selection baseline | [Selection](notes/xy-investigation.md) |
| Can rank predictions repair the full order? | Restricted certificates; an explicit counterexample to the claimed general quadratic preprint | [Rank certificates](notes/sumset-rank-certificates.md) |
| How accurate is the random-input predictor? | Distributional bounds for iid axes, not an algorithmic lower bound | [Projection](notes/sumset-projection.md) |
| Can buckets sort in quadratic time? | Expected quadratic under bounded densities and unit-cost floor | [Random buckets](notes/sumset-bucket-repair.md) |
| Can comparisons supply those buckets? | Charged classification/repair tradeoff; general improvement open | [Comparison buckets](notes/sumset-comparison-buckets.md), [complete pipeline](notes/sumset-structured-repair.md) |
| Can whole runs avoid repeated heap work? | Restricted certificates; fixed finite direction palettes fail | [Runs](notes/sumset-run-certificates.md), [inferred direction](notes/sumset-adaptive-directions.md) |
| What if one axis is arithmetic? | Elementary O(n^2) full sort with all searches and maintenance charged | [One progression](notes/sumset-one-progression.md) |
| What if an axis has r progression pieces? | O(n^2 log(r+1)) including merging; two charged discovery rules | [Covers](notes/sumset-progression-cover.md) |
| Is small perturbation enough? | Margin certificate; cubic pair reversals and exact-cover obstruction | [Stability](notes/sumset-progression-stability.md) |
| Can a near-affine axis help? | Monotone gaps give O(n^2 log(W+1)) in the stated RAM model; quadratic when W=O(1) | [Near-affine sorting and exact frontier](notes/sumset-monotone-gaps.md) |
| Can level concatenation or a sharper frontier remove the merge cost? | Quartic repair inversions and linear live-list overlap for this representation only | [Level obstructions](notes/sumset-level-obstructions.md) |
| What if one axis lies on a polynomial-span lattice? | O(n^2) using exact real arithmetic and bounded-index radix sorting, including coordinate searches | [Implementation and proof](sumset_lattice.py) |
| What if supplied Y_j=A_j+alpha*j? | O_p(n^2) using exact real arithmetic and bounded-index radix sorting; integer 0<=A_j<=n^p, fixed p, alpha in [0,2] | [Statement, proof and scope](notes/sumset-lattice-drift.md) |
| Can that representation be found from Y? | O_p(n log(n+1)) discovery of unknown shift, positive scale, coordinates and drift in the given order; accepted cases sort in O_p(n^2); bounded relaxation, exact data only | [Discovery theorem and limitations](notes/sumset-lattice-drift.md#6-discover-the-certificate-from-y) |
| Can the useful order be hidden too? | At supplied positive scale, O_p(n^2) discovery and full sorting, including repeated residues; exact data only. The next row removes supplied scale by a different route | [Unordered discovery](notes/sumset-lattice-drift.md#7-unordered-discovery-with-supplied-scale) |
| Can both scale and order be omitted? | Proved restricted O_p(n^2) discovery and full sorting for Y_i=t+g*A_i+h*B_i with integer coordinates in [0,n^p], fixed p; no supplied generators, coordinates or order. Acceptance allows relaxed coordinate bounds | [Joint recovery theorem and bounded relation proof](notes/sumset-lattice-drift.md#8-joint-recovery-through-bounded-integer-relations) |
| Can arbitrary inputs be transformed into that class? | Closed negative at fixed rank: polynomial coordinates require Theta_p(n/log(n+1)) generators in the worst case. O(n)-bit integer realizations always exist; no quadratic construction or growing-rank sorter found | [Order transformations and the remaining DAG route](notes/sumset-order-transformations.md) |
| Do fully sorted local blocks supply the needed order certificate? | Grid plus sorted b-by-b tiles retains Theta(n^2 log(n/b)) abstract extension entropy as n/b grows; a witness retains this scale even with free coarse global separation. Extra relations between pieces are still needed | [Local-block and bucket certificates](notes/sumset-order-transformations.md#fully-sorted-local-blocks-still-fail-the-entropy-target) |
| Can a shared gap order reconstruct the global ranks? | Exact reduction to colored-event precedence counts, including ties. Direct aggregation is cubic; two generic balanced-word aggregations recover binary matrix multiplication. No matrix-product hardness claim for realizable X+Y words | [Global gap aggregation and its cost](notes/sumset-structured-repair.md#6-an-exact-global-transformation-into-a-colored-sequence) |

## Reproduce

Python 3.10+, standard library only. From the repository root:

```sh
python3 -m xy.verify --verify
```

Individual commands:

```sh
python3 -m xy.drop_method_checks --verify
python3 -m xy.subset_sum_transfer --verify
python3 -m xy.xy_selection --verify
python3 -m xy.sumset_ranks --verify
python3 -m xy.sumset_projection --verify
python3 -m xy.sumset_buckets --verify
python3 -m xy.sumset_partition --verify
python3 -m xy.sumset_repair --verify
python3 -m xy.sumset_runs --verify
python3 -m xy.sumset_adaptive_runs --verify
python3 -m xy.sumset_one_progression --verify
python3 -m xy.sumset_progression_cover --verify
python3 -m xy.sumset_progression_stability --verify
python3 -m xy.sumset_monotone_gaps --verify
python3 -m xy.sumset_lattice --verify
python3 -m xy.sumset_merge_obstructions --verify
python3 -m xy.sumset_merge_frontier --verify
python3 -m xy.sumset_quadratic_axis --verify
python3 -m xy.sumset_drift_discovery --verify
python3 -m xy.sumset_unordered_drift --verify
python3 -m xy.sumset_rank_two --verify
python3 -m xy.bounded_relations --verify
python3 -m xy.sumset_rank_two_discovery --verify
python3 -m xy.sumset_order_transforms --verify
python3 -m xy.sumset_block_certificates --verify
python3 -m xy.sumset_gap_aggregation --verify
```

Generated data are in `xy/results/`; `python3 validate_artifacts.py` checks
both tracks' JSON/JSONL syntax. The projection diagnostics additionally use
`--experiment`. Historical timing data have their provenance recorded in the
selection note; timings are not proofs. The optional benchmark is
`python3 -m xy.benchmark_xy --sizes 255 --repeats 3`.

## Assessment

The research question is which efficiently discoverable structure in one
axis permits a charged full sort, and where those sufficient conditions end.
Solving a family chosen because earlier implementations did not handle it
does not establish progress on unrestricted X+Y worst-case complexity.

The constructions reuse classical counting, projection, sorting and data
structures. The exact-progression theorem is an elementary restricted case;
priority has not been established. The monotone-gap repair principle is
classical Kravets–Park row-sorting machinery. Mathematical correctness,
sharpness and novelty are separate questions. New claims belong here only
with their assumptions, proofs and limitations made explicit.

The lattice-with-drift theorem is the structural statement to assess;
j^2+sqrt(2)*j is one example. A computed rational approximation gives bounded
integer coordinates and a small exact progression of errors. Sorting the
errors and the integer keys finishes the full order. Second differences and
capped Euclid now discover a certificate from the axis itself, including
unknown translation and scale, in O_p(n log(n+1)) time. The guarantee depends
on the supplied sequence order. With the positive scale supplied instead,
rotation-orbit recognition recovers a valid order in O_p(n^2), including
repeated residues. Both use exact data and slightly relaxed coordinate
bounds. The joint detector below avoids reconstructing that particular
scale and order.

The joint route uses a bounded rank-two representation
Y_i=t+g*A_i+h*B_i. Discovery makes at most n bounded three-number relation
queries, with rational degeneracies and common denominators controlled.
The default implementation now supplies those queries using Bergman's
classical planar reduction with a proved stopping rule and bounded searches.
A conservative O(log^9(T+2)) bound includes its integer bit work; for
T=2n^(2p), discovery plus output sorting is O_p(n^2). This is an asymptotic
theorem in the exact real model, not a measured practical speedup. The
symbolic test oracle remains only as a separate verification tool.

This closes the restricted joint-discovery milestone. It supplies no
general-input bridge: fixed bounded rank excludes generic real axes. The
[next-step gate](notes/sumset-lattice-drift.md#87-gate-for-work-on-unrestricted-inputs)
requires all transformation and merging work to be charged. The
[subsequent transformation check](notes/sumset-order-transformations.md)
rules out a universal joint embedding into that fixed-rank class: some
strict sum orders force exponential coordinate ranges. Integer realizations
with O(n) bits always exist, but no quadratic construction or sorting
consequence follows. A sparse comparison DAG is a different sufficient
representation; the immediate-local construction leaves too many linear
extensions, and a useful cheap general construction remains open here.
The block follow-up strengthens that limitation: even complete orders of
small Cartesian tiles leave superlinear extension entropy in this
certificate, including a family with coarse global separation supplied.
Fast compact local orders are already available in the 3SUM literature;
retaining only tile chains discards the extra additive relations a useful
global merge must exploit. These are elementary certificate bounds, not
numerical sorting lower bounds or a new local-sorting algorithm.
The shared-gap follow-up retains the whole order in an O(n^2)-symbol
sequence and reconstructs exact sum ranks, but the reference decoder is
cubic and catalog construction still costs O(n^2 log n). Generic sequence
aggregation can recover a binary matrix product; those constructed words
need not be realizable gap orders. Any speedup must charge construction
and exploit the actual translated-gap constraints, or use another route.

The [literature assessment](notes/sumset-lattice-drift.md#9-literature-boundary-and-novelty-assessment)
compares primary sources on bounded-integer X+Y, real sumsets, bimonotone
enumeration and integer-relation discovery. No exact prior match was
identified in those sources. Novelty remains unestablished, the discovery
lemma uses elementary classical arithmetic, and the restricted combination
still needs a convincing application or broader structural consequence.
Constructive Freiman algorithms are a relevant comparison, but their
small-doubling integer-set assumptions do not cover the full class here.

## Foundational references

- [Fredman (1976), How good is the information theory bound in sorting?](https://doi.org/10.1016/0304-3975(76)90078-5): quadratic comparison bounds do not supply quadratic total time.
- [Lambert (1992), Sorting the sums (x_i+y_j) in O(n^2) comparisons](https://doi.org/10.1016/0304-3975(92)90089-X): an explicit comparison-efficient algorithm; bookkeeping remains part of the cost.
- [Open Problems Project, Problem 41](https://topp.openproblem.net/p41): the general problem and classical bibliography, not a novelty certificate for our restricted results.

Adding these references does not complete the prior-art search for the
lattice-with-drift reduction. Priority remains unestablished.
