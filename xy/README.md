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
row explicitly uses a different, stronger floor model. Bit costs are separate.
The integer/real split is compatible with the standard real RAM in
[Fischer, Section 2](https://arxiv.org/html/2410.21953v1); it is not an
assumption of arbitrary real-to-word conversion.

| Question | Status | Argument |
|---|---|---|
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
| Can the useful order be hidden too? | Positive scale must be supplied; jointly unknown scale and order remain open. At that scale, O_p(n^2) discovery and full sorting, including repeated residues; exact data only | [Unordered discovery](notes/sumset-lattice-drift.md#7-unordered-discovery-with-supplied-scale) |
| Can both scale and order be omitted? | Conditional reduction: n bounded three-number integer-relation queries suffice. Same-model fast relation discovery is still missing. Supplied general rank-two coordinates now sort in O_p(n^2) | [Joint recovery reduction](notes/sumset-lattice-drift.md#8-joint-recovery-through-bounded-integer-relations) |

## Reproduce

Python 3.10+, standard library only. From the repository root:

```sh
python3 -m xy.verify --verify
```

Individual commands:

```sh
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
python3 -m xy.sumset_rank_two_discovery --verify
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
bounds. Recovering scale and ordering jointly within the quadratic budget
remains open.

The new route avoids recovering the original scale or order: a bounded
rank-two representation Y_i=t+g*A_i+h*B_i is enough. Supplied coordinates
sort quadratically. Discovery reduces to n bounded three-number integer
relations, with rational degeneracies and common denominators controlled.
This is a conditional reduction, not a completed quadratic detector: the
test-only relation oracle inspects exact symbolic coefficients or enumerates
solutions and does not meet the target computational model and cost.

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
