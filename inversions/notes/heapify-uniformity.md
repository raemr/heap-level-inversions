# Floyd heap construction preserves the uniform law

Correction to earlier wording: applying standard bottom-up Floyd heap
construction to a uniform random permutation of distinct labels produces a
uniformly random valid heap. Thus our law also describes the output of that
particular algorithm on that input model. It is not a claim about arbitrary
insertion sequences, updates, or every procedure called heapify.

This is classical. Doberkat, *An Average Case Analysis of Floyd's Algorithm to
Construct Heaps*, Information and Control 61 (1984), 114-131, states the
randomness-preservation property on p. 115 and attributes it to Knuth,
*The Art of Computer Programming*, Vol. 3, Section 5.2.3. The indexed primary
paper text was inspected; full-PDF retrieval was blocked.
[Paper](https://core.ac.uk/download/pdf/82135122.pdf).

## Equal-fiber proof

For a fixed rooted binary shape T, let t_u be the size of the subtree at u.
Every output heap has exactly product_u t_u input permutations under standard
bottom-up sift-down construction.

First consider a single root sift-down, with both child subtrees already heaps.
Fix the resulting heap H. For each vertex v, construct one preimage by moving
H(v) to the root and moving every other value on the root-to-v path down one
edge. Off-path values are unchanged. Both child subtrees are still heaps:
a moved value becomes smaller, and on-path order is preserved. Forward
sift-down follows this same path because at each step its path child carries
the former parent's smaller value; it stops at v. Conversely, any preimage
is determined by the vertex where the original root value stops. Hence a
root sift-down has exactly |T| preimages in its domain of heap-ordered children.

Induct on the child subtrees. Their construction fibers have constant sizes,
regardless of their label sets. Multiplying these sizes by |T| gives
product_u t_u for the entire tree. Uniform inputs therefore give uniform
outputs. This argument also covers incomplete binary trees.

The script exhausts every input permutation through n=8, verifies this exact
fiber size, and compares the induced cross-level inversion distribution with
the independent frontier counting recurrence:

```sh
python3 -m inversions.heapify_uniformity > inversions/results/heapify-uniformity.json
```

This supplies a concrete interpretation: I measures residual disagreement
between depth and rank after Floyd construction. It still does not show that
I determines a subsequent operation's comparison count or gives an algorithmic
speedup.
