# How the investigation developed

This is a reconstruction from the initiating user prompts, recovered earlier
conversation context, and the repository's earliest snapshot and commit history.
It is not a verbatim transcript: some early assistant replies are only partly
recoverable. The distinction below is between questions that prompted a new
investigation and mathematical implications actually proved. Later corrections
are included rather than retroactively attributed to the first discussion.

## 1. Heap construction cost led to a different counting question

The initial question tried to derive heapify's work by combining two smaller
heaps and adding a swap and further rebalancing. The correction was that root
repair follows one downward path. On a perfect tree, T(h)=2T(h-1)+O(h), and
summing work over node heights gives linear total construction time.

The next question asked whether an array has log(n-2) valid heaps. That changed
the object from algorithmic work to the number of valid labelings on a fixed
shape. The latter depends only on relative ranks of distinct labels, so using
1,2,98,99 instead of 1,2,3,4 does not change the count. The four-node count is
3, coincidentally n-1; the five-node count is 8. The classical general count
is n!/product_v(t_v).

## 2. The handwritten sequence counted restricted symmetries

The clarification that the counted symmetry line must reach the bottom changed
our interpretation of the handwritten table. It was not the count of all
valid heap labelings. Let h=floor(log_2 n), m=n-(2^h-1), the number of occupied
positions on the bottom level. The convention counts perfect subtrees reaching
that level, with

$$s(n)=\sum_{k\ge1}\lfloor m/2^k\rfloor.$$

The handwritten values include an extra default 1, so they are 1+s(n).
For example n=13 has m=6 and value 1+3+1=5; n=31 has m=16 and value
1+8+4+2+1=16. Removing the default leaves s(n).

This counts swap locations. It is not the number of heaps or even the number
of transformations. The generated group has 2^s elements; nested swaps need
not commute. Other shape automorphisms may be omitted by the bottom-reaching
restriction, as at n=8.

## 3. The sum exposed Legendre's formula

The classical identities give

$$s(n)=m-\operatorname{popcount}(m)=\nu_2(m!).$$

The factorial identity counts one factor of 2 from each even integer, a second
from each multiple of 4, and so on. This explains the same floor sum without
requiring a new number-theoretic theorem. It also identifies 2^s as the largest
power of 2 dividing m!, matching the order of the bottom-reaching swap group.
This connection explains the original sequence; it does not imply the later
inversion asymptotics.

## 4. A stronger ordering condition introduced LOHs

The next substantive pivot was the user's question about heaps whose entire
levels are ordered. In min-heap orientation, the condition is
max L_d < min L_(d+1). Within a level, labels remain unordered.

This matches the layer-order condition studied in layer-ordered heaps (LOHs).
The algorithmic literature allows other layer-growth parameters; our instance
uses the prescribed binary-tree levels. Their label sets must be consecutive
rank blocks, so the count is product_d(l_d!). The user had proposed the
condition; the literature lookup supplied the existing name and context.

References: Pennington, Kreitzberg, Lucke and Serang,
[Optimal construction of a layer-ordered heap](https://arxiv.org/abs/2007.13356),
and Serang, [selection on X+Y](https://pmc.ncbi.nlm.nih.gov/articles/PMC8114817/).

## 5. The next question opened two branches

The user explicitly asked both about an X+Y connection and a residual between
heap counts and symmetry counts. These became parallel investigations.

For X+Y, the motivation came from the published use of LOHs in selecting the
k smallest Cartesian sums. We tested whether subtree symmetries or level
disorder might reduce the selection work. The later implementation and proof
showed that subtree automorphisms preserve abstract product-heap traversal
work under the stated tie convention. Within-layer permutations likewise
preserve LOH product blocks and their bounds. Rank information alone also
cannot determine sum ordering, because numerical gaps matter. No resulting
speedup was established.

For counting, subtracting the number of swap locations from the number of
heaps mixes different objects. The meaningful operations are subtracting the
LOH count from the heap count, or quotienting valid labelings by a symmetry
group. A statistic grading the former while respecting the latter connects
the questions.

## 6. Cross-level inversions supplied that statistic

Define I(A) to count shallower/deeper pairs whose labels are in reverse order.
It vanishes exactly for layer-ordered heaps and is invariant under rooted
shape automorphisms. Same-level comparisons are excluded deliberately.

$$P_T(q)=\sum_{A\text{ valid heap}}q^{I(A)},\quad
P_T(1)=\frac{n!}{\prod_vt_v},\quad P_T(0)=\prod_d l_d!.$$

The symmetry action is free for distinct labels, so P_T(q)/|G| counts orbits
by I. In particular (P_T(q)-P_T(0))/|G| counts non-LOH orbits. This addresses
the residual question coherently. At five nodes P_5(q)=4+2q+2q^2: eight heaps,
four LOHs, and four non-LOHs distributed across two positive inversion counts.

## 7. Enumeration led to a probabilistic problem

Assign labels in increasing order to available frontier vertices. Choosing a
vertex at depth d adds one inversion for each already chosen deeper vertex.
This gives the exact distribution recurrence. The first repository snapshot
already includes that recurrence and a proof of the limiting quadratic mean.

Once the distribution was defined, the questions became the typical size of I,
its fluctuations, and dependence on levels. The classical uniform frontier
rule, choosing an available root with probability proportional to its subtree
size, has an independent exponential-clock realization. Pair comparisons become
races between paths, yielding exact finite means and a convergent limiting
series. The classical clock generator is machinery, not a new sampler claim.

## 8. Reviews drove the refinements

The subsequent commits develop concentration, cubic variance bounds, q-series
and certificates, exact covariance races, a block variance limit and CLT,
the linear mean correction, geometric block tails, and bounded weighted joint
limits. The user-supplied reviews then prompted the positive logarithmic mean
term, full signed-weight positivity, corrected q-hook comparisons, a quantitative
Gaussian bound, and a closer BMC literature comparison.

Two corrections narrow the framing. Ordinary BFS inversions are not the
Bjorner-Wachs q-hook statistic. Existing BMC theory covers the additive
Gaussian step after the explicit embedding; the heap-specific reduction and
refinements are the remaining candidates for contribution.

A separate earlier assistant claim was wrong: standard Floyd construction on a
uniform random permutation does produce a uniform heap. The later equal-fiber
proof corrects this. It gives the statistic an interpretation as disorder left
after construction, without establishing a runtime consequence.

Most recently, Euler's second sum reduced the logarithmic coefficient to one
q-product, and height-index races extended certified mixed-covariance values
through h=32. Those calculations do not prove a second-order variance limit.

## Outstanding fronts

The authorized next research fronts remain: the bounded mean remainder's
possible limit; the second-order variance correction; sharper Gaussian error
bounds; incomplete last levels; a broader pair-to-additive reduction; and
precise prior-art comparisons. The X+Y branch needs a separately specified
mechanism beyond subtree symmetry before another speedup claim is justified.
Email outreach remains on hold. This history records the basis for those
fronts; it does not mark their open problems as solved.
