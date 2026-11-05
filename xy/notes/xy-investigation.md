# X+Y: algorithms, symmetry invariance, and measured regimes

Status: Closed negative for symmetry-based improvement of the tested traversal; known selection baselines.

## Problem and baseline

Given numeric arrays X,Y, return k smallest Cartesian sums, retaining
multiplicity. Output order is unrestricted. This is distinct from returning
only the kth value or requiring the k outputs to be sorted.

[Serang (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8114817/) gives an
O(n+k) LOH-based method for arbitrary length-n inputs, and describes prior
heap-selection methods attaining the same order. His Eq. (1), credited to
Kaplan et al., supplies a unique-parent product tree. The input-reading and
output costs already give Omega(n+k) for arbitrary inputs. Existing prepared
heaps permit a different query model; Frederickson's method gives O(k) heap
selection after preprocessing. None of those algorithms originates here.

Our ordinary binary-queue implementation uses O(k log(k+1)) query time and
O(k) extra space on two already-valid heaps. It evaluates at most 1+4(k-1)
sum keys, and performs no linear heap-validation pass. If inputs are arbitrary,
heap construction adds O(n). This simple baseline is useful for small k but
does not improve on optimal prepared-heap selection.

## A precise negative result for the symmetry idea

Use zero-based array indices. Product vertex (i,j) has children

- (i,2j+1) and (i,2j+2), when present;
- additionally (2i+1,0) and (2i+2,0) when j=0.

Each nonroot pair has exactly one parent, so no visited set is needed. Every
edge increases the sum key because X,Y are min-heaps.

Let phi,psi be rooted shape automorphisms of the input trees, and move labels
with their vertices. The mapping (i,j)->(phi(i),psi(j)) is an isomorphism of
these product trees: it preserves the root, all child relations, the special
condition j=0, and numeric keys. With distinct Cartesian sums, a best-first
traversal therefore pops corresponding vertices at every step. It has exactly
the same pushes, pops, frontier sizes, and evaluated sum values after any k.

Thus rearranging inputs by these heap symmetries cannot reduce this traversal's
abstract work. With ties, an index-based tie rule can break the correspondence;
the statement then requires a tie rule transported through the isomorphism or
processing complete equal-key groups. It is not a claim about machine cache
effects, arbitrary heap layouts, or every conceivable X+Y algorithm.

For LOH selection, within-layer permutations likewise preserve each layer
product's multiset and min/max bounds. The inversion statistic also ignores
numeric gaps, which are crucial to comparisons between sums. These two
observations give no route to an I-driven improvement for either baseline.

## Implemented methods and correctness

`xy_selection.py` contains four methods:

1. Best-first product-tree query on prepared binary heaps.
2. Heapify both arbitrary arrays, then use method 1.
3. Serang's LOH min/max frontier phases, followed by one-dimensional selection.
4. Sort the axes, then lazily merge sorted rows.

The LOH prototype uses randomized quickselect, giving expected-linear selection
rather than the paper's deterministic worst-case guarantee. All methods retain
duplicate sums and accept negative values. They were checked against explicit
Cartesian sorting for all k on 2,125 small array-size/input cases (four methods
per case). A further 160 randomly generated shape-automorphism cases had
identical product-heap operation counts and outputs. The invariance argument
above, rather than those examples alone, explains the result.

## Benchmark

Three input families (uniform, exponential, clustered), three sizes, three k
values, four methods, and three timing repetitions were used. The full data,
seeds implicit in the benchmark generator, Python version, operation counters,
and median timings are in `xy/results/xy-benchmark.json`. Raw repetition timings
are omitted. The saved run used Python 3.12.14 on
Linux-6.18.57-x86_64-with-glibc2.39; these are historical measurements from that
environment, not measurements on a reader's current machine.

Selected uniform-input medians, in milliseconds:

| n per axis | k | Prepared-heap query only | Heapify + query | LOH build + query | Sort + row merge |
|---:|---:|---:|---:|---:|---:|
| 255 | 4,096 | 4.623 | 4.881 | 2.132 | 2.701 |
| 4,095 | 4,096 | 5.070 | 4.956 | 4.253 | 3.222 |
| 16,383 | 16 | 0.018 | 0.981 | 8.867 | 3.571 |
| 16,383 | 4,096 | 4.923 | 6.014 | 11.405 | 6.762 |

The prepared-heap column excludes preprocessing and cannot be used to claim
an end-to-end speedup on arbitrary inputs. Timings include counters and Python
allocation overhead. `heapq` and built-in sorting benefit from compiled code;
our quickselect loops are Python. No comparison with optimized published LOH
code, soft heaps, or Frederickson selection was performed. Three repetitions
are enough for exploration, not a robust performance study. Near-equal numbers
can reverse due to measurement noise.

There are useful implementation choices here: lazy traversal for a small query
on prepared heaps, and switching to bulk selection when frontier work grows.
Those choices are known and the crossover is platform-dependent. The data
does not demonstrate an asymptotic improvement or a new use of heap symmetry.

```sh
python3 -m xy.xy_selection --verify
python3 -m xy.benchmark_xy
```

## Decision

The separate [rank-certificate investigation](sumset-rank-certificates.md)
addresses full sorting. It provides a conditional sorting reduction, exact
convolution brackets, a restricted lower bound for block-maxima summaries,
and a cubic counterexample to the 2025 insertion-sort preprint. These do not
give an improved general full-sorting algorithm.

[Two-sample rank projection](sumset-projection.md) gives a distributional
continuation: expected maximum rank error O(n), and O(n^2) batch prediction
for uniform inputs. The generic sorting-repair bound remains O(n^2 log n).

Keep X+Y as a tested limitation and separate engineering experiment. The
probabilistic heap statistic does not currently justify an X+Y research claim.
Any further algorithmic project should start from a different advantage—such
as repeated-query preprocessing, external-memory locality, or a specific
numeric input distribution—and compare against the relevant strongest baseline.
