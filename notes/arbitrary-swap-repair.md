# Exact swap repair of heap levels: exploratory computation

Exploratory exact computations for arbitrary swaps. Python 3.10+; standard library only.

## Run

```sh
python3 arbitrary_swaps.py --max-height 5 --output results/arbitrary-swaps.json
```

`--max-height 4` stops at 31 nodes and is much faster. Use a maximum height of
at least 3 because the independent 15-node checks are part of the workflow.
The default is 4. The included results use 5 (63 nodes). The mathematical outputs are deterministic.

## Model

Labels are distinct ranks 1,...,n on a perfect binary tree, where
n=2^(h+1)-1. A valid min-heap respects all parent-child inequalities.
A target LOH has all shallower-level labels smaller than all deeper-level labels.
Within-level order is free.

I is the number of pairs with a shallower node carrying the larger label.
S is the minimum number of arbitrary two-position swaps needed to reach any LOH.
Intermediate arrays need not be heaps. Comparisons needed to determine ranks
are not counted by S; this is an edit distance, not total algorithm runtime.

The existing repository already treats a different operational model:
rank-adjacent exchanges, preserving heap validity, have exact distance I.
See https://github.com/raemr/heap-level-inversions/blob/main/notes/depth-words-and-conversion.md
The present experiment concerns arbitrary swaps instead.

## Exact reduction

Let A[d,e] count elements currently at depth d whose rank belongs in target
depth e. For these trees target_depth(rank)=floor(log2(rank)). Row and column
sums both equal the level sizes, so the off-diagonal entries form a balanced
directed multigraph on levels, with A[d,e] edges d -> e.

Let M=sum(d != e) A[d,e], the number of elements on an incorrect level.
Let C_max be the largest possible number of directed cycles in a decomposition
of all these off-diagonal edges. Then

    S = M - C_max.

Why: any assignment to legal target slots induces a permutation of elements.
A length-l cycle of that permutation costs l-1 arbitrary swaps, and every swap
changes the permutation's number of cycles by at most one. Maximizing the
number of cycles over legal assignments minimizes swaps. Every correctly placed
element can be a fixed point in an optimum. If a destination cycle visits a
level twice, it can be split at that level, increasing the number of cycles.
Thus the remaining optimum is exactly a maximum decomposition into simple
directed cycles of the level graph. Conversely, each such decomposition can be
realized with actual elements and l-1 swaps per cycle.

This is the established colored-token-swapping / maximum-cycle formulation
specialized to heap levels, NOT a claimed new general theorem.

It immediately gives ceil(M/2) <= S <= M (and a strict upper bound M-1 if M>0).
More precisely, if at most q levels participate in misplacements, then
S <= (1-1/q)M, because simple cycles have length at most q. The full matrix
determines S, whereas M alone need not. I alone also does not determine S.

## Concrete 15-node counterexample

Both arrays below are valid heaps and have I=5:

    A = [1,2,3,4,5,6,12,7,8,9,10,11,13,14,15]
    B = [1,2,4,3,5,8,9,6,7,10,11,12,13,14,15]

A has M=2 and S=1: exchange values 12 and 7.
B has M=6 and S=3: exchange values (4,3), (8,6), and (9,7).
The lower bound M/2 proves these explicit repairs are optimal.

Across all valid 15-node heaps, I=5,6,7,8 each occurs at both S=1 and S=3.
The I ranges at fixed S are:

| S | Minimum I | Maximum I |
|---|---|---|
| 0 | 0 | 0 |
| 1 | 1 | 8 |
| 2 | 2 | 12 |
| 3 | 5 | 16 |
| 4 | 11 | 18 |

At 31 nodes, M itself ceases to determine S: the included explicit witnesses
have M=8 but S=4 and S=5 respectively. In the first case the movement graph is
four 2-cycles. In the second it is one 2-cycle and two 3-cycles. Their costs are
4 and 1+2+2=5. See `same_M_counterexample_n31` in results/arbitrary-swaps.json for all labels,
depth words and matrices.

## Exact weighted results

All averages below are for UNIFORM VALID LABELED HEAPS, not uniform depth words.
Displayed decimals are rounded from exact rational calculations. Correlations
are floating-point evaluations of exact rational moments.

| n | E[I] | E[S] | E[S]/n | Corr(I,S) | Corr(M,S) |
|---|---|---|---|---|---|
| 7 | 0.500000 | 0.400000 | 0.057143 | 0.912871 | 1.000000 |
| 15 | 3.975000 | 1.536131 | 0.102409 | 0.797556 | 0.999171 |
| 31 | 21.323580 | 4.131262 | 0.133267 | 0.779270 | 0.990620 |
| 63 | 98.143315 | 9.611466 | 0.152563 | 0.762964 | 0.983772 |

Examples of exact means:

    E[S_7]  = 2/5
    E[S_15] = 659/429
    E[S_31] = 6248104069/1512395820
    E[S_63] = 1676168392714721931450732557/174392586840093308276990400

These sizes do not establish convergence of E[S]/n, a limiting constant,
a limit law, or an asymptotic correlation. No such claim is made.

## How the computation works

List vertices in increasing label order and record their depths. This depth
word w has I equal to its ordinary inversion count. After r[d] labels have
been placed at depth d, the number of available nodes there is
2*r[d-1]-r[d]. Assigning the next rank to depth d multiplies the count of
partial heaps by this number and adds sum(e>d) r[e] inversions.

The dynamic program merges histories with identical current A matrices.
That matrix determines the r[d], future transitions, and the eventual S.
Alongside its count it retains the sum of I and sum of I^2. Final states then
give exact joint (S,M) distributions and mixed moments with I.

There are only 7, 155 and 33,838 final matrices at n=15,31,63 respectively.
The large labeled-heap spaces are handled by exact multiplicities, not by
sampling or enumerating each labeled heap.

The cycle solver chooses a nonzero directed edge, tries every simple directed
cycle containing it, removes that cycle, and recurses with memoization. Every
optimal cycle decomposition contains one of those choices, so this recurrence
is exhaustive. It is an exact small-instance solver, not a polynomial-time
algorithm claim.

## Validation

1. All permutations through n=8 are filtered for heap validity and checked
   against independently computed shortest paths in the full depth-word graph.
2. The matrix/cycle formula is also compared to shortest paths for EVERY word
   in those small graphs, including non-heap-realizable words.
3. At n=15, a separate breadth-first search covers all 45,045 depth words with
   the root fixed. The matrix formula agrees at every state. Fixing the root
   loses no optimum because it is already in the correct class; its loop can
   always be separated from any destination permutation cycle.
4. All 279 feasible n=15 heap depth words are enumerated with exact frontier
   multiplicities, accounting for all 21,964,800 labeled heaps. Their means
   and joint (S,M) distribution agree with the separate matrix-state DP.
5. At every perfect size through 63, total DP multiplicity equals the independent
   tree-hook formula n!/product(subtree sizes). The n=31 count is
   74,836,825,861,835,980,800,000.

The independent graph checks cover small cases. Larger values rely on the
proved recurrences plus these cross-checks; they are not independent exhaustive
shortest-path checks on every labeled 31- or 63-node heap.

## Research assessment and next step

The scalar I measures pairwise disorder, while unrestricted repair depends on
level misplacements and their cycles. The exact reduction is standard prior
art. The concrete counterexamples and finite uniform-heap statistics are useful
project-specific findings; priority for those statistics is not established.

The promising next mathematical problem is the limiting random level-transport
matrix, followed by its maximum-cycle functional: can S/n be proved to converge,
and can its limit and fluctuations be computed? First establish concentration
or a law of large numbers for matrix entries. Computing E[M] is a simpler first
target, since M already sandwiches S within a factor two. This is a proposed
research program, not a theorem proved by the current experiment.

An alternative question is whether requiring the heap condition after every
arbitrary swap changes the optimum. This investigation does NOT settle that
question. It also does not settle the complexity of optimal repair on the
heap-restricted family. General colored-token swapping on a complete graph is
NP-hard with unbounded colors; that result cannot simply be transferred to
heap-derived instances, whose colors are levels and satisfy extra constraints.

## Primary references and priority boundaries

- Yamanaka et al., Swapping Colored Tokens on Graphs (2018), especially section
  4.4: exact optimum via maximum cycle covers; fixed-parameter tractability in
  the number of colors. https://arxiv.org/html/1803.06816v1
- Bonnet, Miltzow and Rzazewski, Complexity of Token Swapping and Its Variants,
  Algorithmica 80 (2018), section 7: color digraph and general complete-graph
  hardness. https://doi.org/10.1007/s00453-017-0387-0
- Serang, Optimally selecting the top k values from X+Y with layer-ordered heaps,
  PeerJ Computer Science 7:e501 (2021): linear-time LOH construction by removing
  largest layers using selection. https://pmc.ncbi.nlm.nih.gov/articles/PMC8114817/

A bounded literature search found these directly relevant precedents. It does
not establish that the uniform-heap repair statistics or all possible
specializations are new.
