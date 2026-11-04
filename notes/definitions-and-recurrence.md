# Definitions and exact counting

Fix a complete binary tree T with n distinguishable positions and distinct labels
1,...,n. A heap labeling A increases along every edge away from the root. Define

$$I(A)=\#\{(u,v):d(u)<d(v),\ A(u)>A(v)\},\qquad
P_T(q)=\sum_{A\text{ heap}}q^{I(A)}.$$

Same-depth comparisons are excluded. Ancestor pairs never contribute, because
the labeling is a heap. The statistic is zero precisely when every value on an
earlier level is smaller than every value on a later level (layer order).

If pi is the breadth-first reading of the vertex labels, then exactly
I=inv(pi)-sum_d inv(pi restricted to level d). The BFS permutation framing is
used by [Defant (2019)](https://arxiv.org/html/1905.02309v3), following Levin,
Pudwell, Riehl and Sandberg. This identity uses the ordinary inversion count
of that BFS permutation; it does **not** identify BFS total inversions with
the Björner-Wachs q-hook statistic. At seven nodes, their distribution degrees
are 9 and 11 respectively, while I has degree 2. The three polynomials are
checked separately by `inversion_conventions.py`. Comparing I with the
q-hook quotient compares different statistics, not the two sides of this
subtraction identity.

Writing level sizes as l_d and subtree sizes as t_v, known counting formulas give

$$P_T(0)=\prod_d l_d!,\qquad P_T(1)=\frac{n!}{\prod_v t_v}.$$

As the standard adjacent-transposition interpretation of inversions, I is also
the distance to a sorted depth word; heap validity does not obstruct the sorting
path and adds no distance ([details](depth-words-and-conversion.md)).

## Frontier recurrence

Assign labels in increasing order. The selected vertices form an ancestor-closed
set. A vertex is available if its parent is already selected (or it is the root).
Adding a vertex at depth d creates one inversion with each already selected
vertex deeper than d; no other inversion is newly completed.

For a perfect binary tree of height h, let r_d count selected vertices at depth d.
After selecting the root, r_0=1. Exactly 2r_(d-1)-r_d positions are available at
depth d. With F(1,0,...,0;q)=1, accumulate

$$F(\mathbf r+\mathbf e_d;q)\mathrel{+}=
(2r_{d-1}-r_d)q^{\sum_{j>d}r_j}F(\mathbf r;q).$$

At the full state (1,2,4,...,2^h), F is P_T. Multiplicity is justified because
every partial labeling with the same level counts has the same number of
available positions at each depth. Each completed labeling has one unique
sequence of chosen positions, so it is counted once.

For an incomplete tree, counts per depth alone do not determine availability.
The implementation instead counts frontier roots by (depth, subtree shape).
Their remaining depth histograms determine all selected-depth counts. Selecting
one of c identical available roots contributes multiplicity c and replaces that
root by its children. This aggregation is exact, not heuristic.

## Symmetries and residual counts

Every rooted shape automorphism preserves depth and I. It acts freely on distinct
labelings: a nonidentity vertex permutation cannot fix a labeling with distinct
labels. Thus each coefficient of P_T is divisible by the group order, and
P_T(q)/|G| enumerates symmetry orbits by I.

Define the bottom-reaching subgroup using swaps at internal vertices whose
subtrees are perfect and reach the deepest occupied level. If that level has
m vertices, the number of these swap locations is

$$s=\sum_{k\ge1}\lfloor m/2^k\rfloor=m-\operatorname{popcount}(m),$$

and the generated group has order 2^s. This is generally smaller than the full
automorphism group. For n=8, s=0, but the right 3-node subtree admits a swap.

For any rooted binary shape, if a(T) counts internal nodes with isomorphic child
subtrees, the full group has order 2^{a(T)}. This follows by recursively taking
the two child automorphism groups, with an additional factor 2 exactly when the
children can be exchanged. Consequently `(P_T(q)-P_T(0))/|G|` counts non-LOH
orbits graded by inversions.

Examples:

$$P_5(q)=4+2q+2q^2,\qquad P_7(q)=48+24q+8q^2.$$

For n=7 the orbit polynomial is 6+3q+q^2. At n=15 the coefficients are not
log-concave: c_1^2<c_0c_2. Therefore neither log-concavity nor a standard
palindromic q-hook product should be assumed.
