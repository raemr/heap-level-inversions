> Background observation: heap validity adds no distance to adjacent-rank
> sorting. The equality below is the usual inversion-distance fact for words,
> not an additional operational model or a separate research contribution.

# An exact operational meaning: distance to level order

An elementary consequence of adjacent-transposition facts for linear
extensions, specialized to depth. The statement holds for any
fixed rooted-tree shape with distinct-label min-heaps, including incomplete
binary trees.

## The depth word

List the vertices in increasing order of their values: v_1,...,v_n. This is a
linear extension of the ancestor order. Write

$$w=(\operatorname{depth}(v_1),\ldots,\operatorname{depth}(v_n)).$$

Then the cross-level statistic is exactly the ordinary inversion number of
this word:

$$I=\#\{i<j:w_i>w_j\}.$$

The heap is level-ordered if and only if this word is weakly increasing.
Depth words are not uniformly distributed under the uniform-heap law. For
perfect b-ary trees the multiplicity of a feasible word is the product, over
its steps after the root, of the current available count b r_{d-1}-r_d.
The prefix constraints are r_d<=b r_{d-1}, with final counts b^d. These are
weighted words with branching constraints, not ordinary unweighted ballot words.

## Allowed operation and exact minimum

An operation exchanges the values with consecutive ranks k and k+1, provided
the resulting assignment remains a valid heap. They can be at distant array
positions, and their numeric gap need not be one.

**Claim.** The minimum number of these operations needed to reach *some*
level-ordered heap is exactly I.

Lower bound: exchanging consecutive ranks exchanges adjacent entries of w.
An adjacent exchange changes its inversion count by at most one. Every target
has zero inversions, so at least I operations are necessary.

Upper bound: if w has an inversion, it has an adjacent descent w_k>w_{k+1}.
The corresponding vertices are incomparable. The earlier vertex cannot be an
ancestor of the later one, because it is deeper; the later vertex cannot be an
ancestor of the earlier one, because their order would violate heap validity.
Swapping two adjacent incomparable elements preserves a linear extension.
Thus this exchange preserves the heap and removes exactly one inversion.
Repeat until w is sorted. This takes exactly I operations and reaches an LOH.

The argument also shows that one can preserve the original within-level order
of vertices by stable sorting the depth word. The final LOH need not be sorted
left-to-right within each level.

## Example

The array representation [1,2,5,3,4] is a valid five-node min-heap with I=2.
One shortest conversion is

$$[1,2,5,3,4]\ \to\ [1,2,4,3,5]\ \to\ [1,2,3,4,5].$$

The exchanges are first values 4 and 5, then values 3 and 4. Both intermediate
arrays are valid heaps. An unrestricted swap of values 3 and 5 would reach
the LOH [1,2,3,5,4] in one step. This explicitly shows why the rank-adjacency
restriction matters: I is not the minimum arbitrary-swap distance.

## Consequences and limits

The previous probabilistic results now describe this exact conversion distance.
For perfect binary trees, a uniform valid heap requires about c n^2 operations
in this model, with I/n^2 converging to c. For perfect b-ary trees the analogous
constant is c_b. Symmetry-equivalent heaps have the same distance because
tree automorphisms preserve depth and I.

This does not establish a lower bound for arbitrary swaps, comparisons,
Floyd heapify, or X+Y selection. Computing the rank order itself can require
sorting. The demonstration algorithm uses O(n log n+I) time and stores its
I-step trace; it is not offered as an efficient unrestricted conversion method.

## Prior-art boundary

Adjacent-transposition graphs of linear extensions are established objects;
see [Ruskey, Generating Linear Extensions of Posets by
Transpositions](https://webhome.cs.uvic.ca/~ruskey/Publications/JCTextension/JCTextension.html).
The general relationship between adjacent-swap distance and inversion/Kendall
distance is also formalized in the [Archive of Formal Proofs](https://isa-afp.org/entries/Swap_Distance.html).
Our application supplies an interpretation for this notebook's statistic, not
a novelty claim for those underlying facts.

The [Hivert-Reiner multivariate hook formula](https://www.lri.fr/~hivert/PAPER/qthook.pdf)
has rational-function weights and assumes recursively labelled forests: each
subtree's labels form an interval. It is not an arbitrary independently
weighted polynomial over vertex pairs. A breadth-first vertex labelling of
a perfect binary tree with height at least two fails the interval condition.
Furthermore, I drops all same-depth comparisons. Therefore direct substitution
into its ordinary q-hook specialization is not justified. This observation
does not rule out a more elaborate relation or an existing equivalent result.

## Verification

`python3 rank_swaps.py --verify` enumerates every valid complete binary heap
through eight nodes. A multi-source breadth-first search from all LOHs computes
the true shortest distances in the allowed-swap graph, independently of the
constructive algorithm. It checks that these distances equal I and verifies
heap validity and a one-unit decrease after every recorded conversion step.
The results are saved in `results/rank-swap-checks.json`.
