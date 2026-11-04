# Cross-level inversions in binary heaps

Exploratory mathematics and reproducible computations, developed from a question
about heap symmetries and layer-ordered heaps. Research notebook, not a claim of
novelty or a peer-reviewed result. Prepared with AI assistance; proofs should be
independently reviewed before being cited as new research.

For a fixed complete binary tree with distinct labels, count pairs `(u,v)` for
which `depth(u)<depth(v)` but `label(u)>label(v)`. Labels are chosen uniformly
among **valid min-heaps**, not by heapifying a random array.

## Results

- An exact dynamic program for the distribution, including incomplete trees.
- A compressed level-count recurrence for perfect trees.
- Symmetry classes obtained by dividing coefficientwise by the automorphism
  group order; the original bottom-reaching symmetry group is also tracked.
- A proof that the expected count divided by `n^2` converges to a positive
  constant along perfect trees, with an explicit convergent series.
- A finite approximation with a proved truncation bound; floating rounding
  error is explicitly separate.
- A variance upper bound O(n^3 log n), proving that I/n^2 converges to the same
  constant in L2, in probability, and almost surely along perfect-tree heights.
- Extensions to perfect b-ary trees, with constants c_b satisfying
  b^2 c_b -> 1/2 as b -> infinity (after taking the height limit for each b).

See [the definitions and recurrence](notes/definitions-and-recurrence.md),
[the limiting-mean proof](notes/limiting-mean.md),
[the concentration proof](notes/concentration.md),
[the branching-factor extension](notes/branching-factor.md), and
[the variance experiments](notes/variance-experiments.md), and
[literature and open questions](notes/literature-and-next-steps.md).

## Reproduce

Python 3.10+; standard library only. From the repository root:

```sh
python heap_level_inversions.py --verify
python limit_constant.py --verify
python limit_constant.py --R 8 --K 16 --exact
python concentration.py --verify
python perfect_ary.py --verify
python sample_inversions.py --verify
```

The first command checks brute-force distributions through 8 nodes, hook-length
totals, LOH constant coefficients and symmetry divisibility through 31 nodes,
and exact moment agreement. The second checks an independent pair-race
calculation against the finite-tree mean and evaluates the limiting series.
The third uses rational arithmetic, giving a fully rigorous but wider enclosure.

`results/` contains numerical outputs, not evidence of publication novelty.
There is no CI workflow and no external dependency installation.

## Current boundary

The limiting-mean argument is written out, but has not received external review.
The statistic's relation to known weighted linear-extension enumerators remains
unresolved. No new X+Y algorithm or runtime improvement has been established.
The sharp variance asymptotics and a nondegenerate fluctuation law remain open;
the concentration result above does not settle either of them.
