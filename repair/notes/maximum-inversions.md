# Maximum cross-level inversions: an exact extremal count

This note concerns distinct-label min-heaps on the usual **complete binary tree**:
all levels except possibly the last are full, and the last is filled left to
right. It gives a direct extremal proof, not a novelty claim.

## Notation

Fix the tree T with vertex set V. A heap labeling is a map A: V -> {1,...,n}
that is a bijection and satisfies A(parent)<A(child). General distinct numeric
values can be replaced by ranks. The depth d(u) is the number of edges from the
root to u, with d(root)=0. Thus

$$I(A)=\#\{(u,v):d(u)<d(v),\ A(u)>A(v)\}$$

counts a shallower node whose value exceeds a deeper node's value. Same-level
pairs are excluded, and ancestor-descendant pairs cannot contribute.
Writing I(H) instead is harmless if H includes both shape and labeling.

## Perfect trees: closed formula

For n=2^{h+1}-1, the maximum is

$$\boxed{I_{\max}(n)=\frac{n(n+5)}6-\frac{n+1}{2}\log_2(n+1)
=\frac{2}{3}4^h-h2^h-\frac23.}$$

In particular it is n^2/6-(n log_2 n)/2+O(n), not merely bounded by n^2/2.

### Step 1: fix two levels d<e

There are a=2^d shallower nodes. Each has exactly b=2^{e-d} descendants at
depth e. Order the shallower nodes by increasing label as u_1,...,u_a.
Every descendant of u_j has larger label than u_j and hence than u_1,...,u_j.
It can form an inversion with at most the remaining a-j shallower nodes.
Therefore

$$I_{d,e}\le b\sum_{j=1}^{a}(a-j)
=2^{e-d}\binom{2^d}{2}=2^{e-1}(2^d-1).$$

### Step 2: attain every one of those bounds at once

Label the tree 1,2,...,n in left-first depth-first preorder: visit the root,
then the entire left subtree, then the entire right subtree, recursively.
This is a valid min-heap since ancestors are visited before descendants.
For every fixed d, all descendants of the first depth-d node are visited
before the second depth-d node, and so forth. Thus every descendant of u_j
at depth e precedes all u_(j+1),...,u_a and contributes exactly a-j inversions.
The same labeling attains the bounds for all d<e simultaneously.

### Step 3: sum

$$I_{\max}=\sum_{e=1}^{h}\sum_{d=0}^{e-1}2^{e-1}(2^d-1)
=\sum_{e=1}^{h}2^{e-1}(2^e-e-1).$$

Use sum_(e=1)^h 4^e=(4^{h+1}-4)/3 and
sum_(e=1)^h e 2^{e-1}=(h-1)2^h+1 to obtain the boxed expression.

For example, at n=7 the preorder heap is [1,2,5,3,4,6,7]. Its two inversions
are the value 5 above values 3 and 4 in the other branch. The maxima at
n=3,7,15,31,63,127 are 0,2,18,106,522,2346.

## Complete trees with an incomplete last level

Put h=floor(log_2 n), N=2^h-1, and m=n-N. There are m occupied nodes at depth h.
Define B(m)=sum_(k=0)^(m-1) popcount(k), and set I_max(0)=0. Then

$$\boxed{I_{\max}(n)=I_{\max}(N)
+m(2^h-1-h)-\frac{m(m-1)}2+B(m).}$$

The term I_max(N) uses the perfect-tree formula (or is zero for N=0).
This is an exact function of n. B can be evaluated in O(log m) arithmetic
steps using, for 0<=r<2^a,

$$B(2^a+r)=a2^{a-1}+r+B(r),\qquad B(0)=0,$$

where the a=0 first term is interpreted as zero.

### Why preorder is still optimal

For any two levels d<e, let b_v be the number of depth-e descendants of
the depth-d node v. If those shallow nodes appear in label order v_1,...,v_a,
the same argument gives I_(d,e)<=sum_j b_(v_j)(a-j).
The rearrangement inequality maximizes that expression by putting larger
descendant groups first. In a complete binary tree these group sizes are
nonincreasing from left to right: full groups, possibly one partial group,
then empty groups. Left-first preorder therefore achieves the maximum for
every level pair simultaneously. For full deeper levels the group sizes tie.

### Where popcount enters

Index the bottom nodes left-to-right by k=0,...,m-1. The depth-d ancestor of
bottom node k has zero-based index floor(k/2^{h-d}) among 2^d nodes.
Under preorder, bottom node k precedes every later node on that shallower
level and follows every earlier one. Its contribution is therefore

$$\sum_{d=0}^{h-1}\left(2^d-1-left\lfloor\frac{k}{2^{h-d}}\right\rfloor\right)
=2^h-1-h-k+\operatorname{popcount}(k).$$

Here we used sum_(j>=1) floor(k/2^j)=k-popcount(k), the same binary identity
that appeared in the earlier symmetry/Legendre investigation. Summing over
k proves the general formula. This is a direct connection through the binary
ancestor indices; it is not a claim that the symmetry count causes the extremal law.

## Scope and interpretation

- These are maxima over all labelings on a fixed complete binary shape.
  The actual I(H) for a particular labeling may be any value in its support.
- If arbitrary tree shapes are allowed, n alone does not specify a shape's
  maximum. A chain has zero inversions for every valid labeling.
- Depth-first order is an extremizer, not a proposed efficient conversion
  algorithm from an existing heap. For a perfect tree either child orientation
  is possible; for incomplete trees the larger descendant groups should come first.
- Combining the repository's E[I]~c n^2 with I_max~n^2/6 gives
  E[I]/I_max -> 6c, approximately 0.16527. This is a fraction of the maximal
  inversion count, not of the maximal swap distance or running time.

## Verification

Run `python3 -m repair.maximum_inversions --verify`. The script checks:

- full permutation enumeration through n=8;
- degree of the existing exact distribution polynomial through n=31;
- an independent max-plus frontier recurrence through n=63;
- actual preorder witnesses and the unsimplified level-pair bound through
  n=1024 and at n=2047,4095,8191;
- the binary-block formula for B(m) against direct summation through m=1024.

Recorded output is in `results/maximum-inversions.json`.
