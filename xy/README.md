# X+Y selection and full sorting

Status: restricted algorithms and obstructions; no improved general
arbitrary-real full-sorting algorithm is established here.

This track is independent of the heap paper. All results specify the output,
input assumptions, arithmetic model and preprocessing cost. An unordered top-k
result does not sort the full Cartesian product. Counterexamples to a repair
representation are not lower bounds on all algorithms.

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
| What if gaps are monotone? | O(n^2 log(W+1)); exact frontier; quartic concatenation and linear-overlap obstruction | [Monotone-gap sorting](notes/sumset-monotone-gaps.md) |
| What if one axis lies on a polynomial-span lattice? | Classical stable-radix bypass in O(n^2), including bounded coordinate searches | [Implementation and proof](sumset_lattice.py) |
| What about j^2+sqrt(2)j? | O(n^2) for arbitrary X; extends to supplied A_j+alpha*j with polynomially bounded integer A_j and alpha in [0,2] | [Exact construction and proof](sumset_quadratic_axis.py), [context](notes/sumset-monotone-gaps.md#12-the-irrational-quadratic-target-is-resolved) |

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
```

Generated data are in `xy/results/`; `python3 validate_artifacts.py` checks
both tracks' JSON/JSONL syntax. The projection diagnostics additionally use
`--experiment`. Historical timing data have their provenance recorded in the
selection note; timings are not proofs. The optional benchmark is
`python3 -m xy.benchmark_xy --sizes 255 --repeats 3`.

## Assessment

The constructions reuse classical counting, projection, sorting and data
structures. The exact-progression theorem is an elementary restricted case;
priority has not been established. The monotone-gap repair principle is
classical Kravets–Park row-sorting machinery. Mathematical correctness,
sharpness and novelty are separate questions. New claims belong here only
with their assumptions, proofs and limitations made explicit.

The former target Y_j=j^2+sqrt(2)*j now has an exact quadratic construction
for arbitrary X. A computed rational approximation separates a bounded
integer coordinate from a small arithmetic progression of errors. Sorting
those errors, normalizing them with a two-list merge, and stable radix
sorting the bounded coordinates finishes the full order. This uses exact
real arithmetic and bounded integer indexing; its Python implementation
checks Q(sqrt(2)) without floating-point comparisons. The restricted
reduction's priority is unestablished. Its hypotheses do not cover arbitrary Y.
