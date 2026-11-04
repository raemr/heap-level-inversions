# Cross-level inversions in random heaps

A min-heap orders ancestors before descendants but leaves much of its rank
order unspecified. This project studies the remaining disorder *between tree
levels*, under uniform valid labeling of a fixed tree. For distinct labels,

$$I(A)=\#\{(u,v):\operatorname{depth}(u)<\operatorname{depth}(v),\ A(u)>A(v)\}.$$

Equivalently, I is the inversion count of the breadth-first reading permutation
minus all within-level inversions. Ignoring within-level order makes I invariant
under tree automorphisms. Its zero set is exactly the level-ordered heaps.

The mathematical question is how far a random ancestor-respecting ordering is
from respecting the entire depth hierarchy. I also equals the shortest distance
to level order when operations exchange consecutive-ranked values and preserve
heap validity. This is a restricted operation model, not a claim of a useful
general heap-conversion algorithm. No X+Y advantage follows merely from I.

## Main results

For perfect binary trees with n=2^{h+1}-1:

- E[I]/n^2 tends to a constant c, with an explicit convergent series.
- A product expansion gives a q-series for c and a certified numerical enclosure.
- Var(I)=Theta(n^3), by joint-density resampling and leaf projections.
- I/n^2 tends to c in L2 and in probability.

The exact distribution recurrence provides checks on these calculations.
The b-ary extension, including b^2 c_b -> 1/2, is a secondary result.
Convergence of Var(I)/n^3 and a central limit theorem remain open.

## Read the arguments

| Topic | Note |
|---|---|
| Definitions, counting recurrence, symmetry groups | [Definitions](notes/definitions-and-recurrence.md) |
| Mean limit and exponential clocks | [Mean](notes/limiting-mean.md) |
| Product formula and certified constant | [q-series](notes/mean-q-series.md) |
| Matching cubic variance bounds | [Variance](notes/sharp-variance-order.md) |
| Independent joint-probability checks | [Covariance races](notes/covariance-races.md) |
| Consecutive-rank swap distance | [Conversion](notes/depth-words-and-conversion.md) |
| Branching-factor extension | [b-ary trees](notes/branching-factor.md) |
| Finite variance data and sampling | [Experiments](notes/variance-experiments.md) |
| Prior art and candidate contribution | [Novelty assessment](notes/novelty-assessment.md) |
| X+Y baselines and the symmetry obstruction | [X+Y investigation](notes/xy-investigation.md) |

## Reproduce

Python 3.10+; standard library only. Use `python3` from the repository root.

```sh
python3 heap_level_inversions.py --verify
python3 limit_constant.py --verify
python3 perfect_ary.py --verify
python3 rank_swaps.py --verify
python3 sharp_variance.py --verify
python3 mean_products.py --verify
python3 covariance_races.py --verify --nodes 5 7 15 31
python3 xy_selection.py --verify
python3 validate_artifacts.py
```

The distribution checks include brute force through eight nodes and independent
counting identities through 31. The swap-distance check uses a separate graph
search through eight nodes. Exact variances through 255 nodes and exploratory
samples through 16,383 nodes are stored in `results/`; the Monte Carlo runs
support conjectures and are not needed for the variance-order proof.

## Status

These are research notes prepared with AI assistance. The arguments require
independent review; a bounded literature search has not established novelty.
Classical counts, weighted-inversion terminology, and adjacent-swap facts are
background. The candidate contribution is the asymptotic analysis of this
particular statistic under the uniform fixed-shape heap law. There is no claim
of a new general X+Y algorithm or a demonstrated application of these asymptotics.
