# A certified value of the arbitrary-swap limit

For the uniform distinct-label min-heap on a perfect binary tree, the
[repair-limit theorem](repair-limit.md) gives S_h/n -> s in probability and L1.
Here S_h is the minimum number of arbitrary two-position swaps to a LOH;
intermediate arrangements need not be heaps. The new certificate gives

$$\boxed{0.174300579922<s<0.174300579981.}$$

It also encloses the limiting fraction mu of elements on the wrong level:

$$\boxed{0.342018087754<\mu<0.342018087872.}$$

These are rigorous arithmetic and truncation enclosures conditional on the
mathematical arguments in the repair-limit note and below. Those arguments
have internal checks but still require independent review. This is not a
claim of established priority or a finite-n error bound.

The certificate uses **no floating-point arithmetic and no LP solver**. All
reported decimal endpoints are rounded outward from exact rational bounds.

## 1. A simple universal lower bound

Index levels by height above the leaves, and let B be a balanced level-to-level
transport matrix with fixed marginals. Define

$$D(B)=\sum_{i>j}B_{ij}.$$

This counts elements that need to move to a deeper level (smaller height).
Every one must participate in at least one downward move, while a swap can
move at most one element downward. Thus S(B)>=D(B) for integer B.

The same inequality holds for the fractional cycle cost L(B): on every
directed simple cycle the number of descending index edges is at most its
length minus one. In LP language the coefficient 1_(i>j) is a feasible dual
solution. This does not say the lower bound is always tight.

For example, among all 15-node heaps the exact weighted counts are
21,862,400 with S=D and 102,400 with S=D+1. So even for valid heaps,
the identity S=D is false in general.

## 2. An explicit family attaining the lower bound

Consider a rational matrix R whose off-diagonal flow is assembled from:

1. two-cycles i -> j -> i;
2. interval cycles i -> j -> j-1 -> ... -> i+1 -> i, where j>=i+2.

A two-cycle uses one swap and has one downward-moving element. An interval
cycle has length j-i+1, costs j-i swaps, and has j-i downward-moving elements.
Therefore this construction realizes cost D(R), and the lower bound proves

$$L(R)=D(R).$$

Diagonal entries represent elements left in place. They can be filled to
match the prescribed marginals once the off-diagonal cycles are chosen,
provided the resulting diagonal is nonnegative. The certificate verifies
this using integers.

## 3. A stability bound transfers the explicit solution

For two nonnegative matrices A and B with the same row and column marginals,

$$\boxed{|L(A)-L(B)|\le\tfrac12\|A-B\|_1.}$$

For integer matrices, realize them as color placements on the same positions.
Within each row/level align as many common colors as possible. The number of
positions whose colors differ is exactly (1/2)||A-B||_1. Both placements have
the same global color counts, so their differing tokens can be permuted into
one another in at most that many arbitrary swaps. The triangle inequality
for distance to the common target gives the displayed inequality for integer
optima S(A), S(B).

For rational matrices, scale both by arbitrary integer multiples of a common
denominator. Divide the integer inequality by the scale and use the fixed-color
integrality gap S(NB)=N L(B)+O_q(1), proved in the repair-limit note. For the
application here, A is strictly positive and B=R is rational. Rational
transport matrices with the fixed dyadic marginals are dense near A;
continuity of L at positive matrices (also proved there) passes the inequality
to A. No continuity assumption at the possibly sparse R is needed.

## 4. Certified CDF values

Recall lambda_j=2^{j+1}-1, p_s=2^{-s-1}, and q_t=-log(1-2^{-t}) for t>=1.
The limiting cell is a_(s,t)=p_s*(F_s(q_t)-F_s(q_(t+1))). Here F_s is the CDF
of the infinite independent exponential path beginning at height s.

For a path truncated at L, partial fractions of its Laplace transform give

$$F_s^{(L)}(q_t)=1-\sum_{j=s}^{L}c_{s,j}^{(L)}(1-2^{-t})^{\lambda_j},$$

$$c_{s,j}^{(L)}=\prod_{\substack{k=s\\k\ne j}}^{L}
\frac{\lambda_k}{\lambda_k-\lambda_j}.$$

Indeed the density transform is product_k lambda_k/(lambda_k+z), whose
distinct simple poles give the displayed survival coefficients. All of the
coefficients and bases are rational, and the exponents are integers.

The independent deleted path has expected time at most 2^-L. The finite-path
density is bounded by lambda_s, so positivity of the deleted time yields

$$F_s^{(L)}(q_t)-\lambda_s2^{-L}\le F_s(q_t)\le F_s^{(L)}(q_t).$$

CDF bounds are also intersected with [0,1]. At q_0=infinity the CDF is exactly 1.

The program computes exact Fraction coefficients, then encloses all remaining
arithmetic on the dyadic grid 2^-256. Each multiplication rounds its lower
endpoint down and upper endpoint up using integer division. Powers are bounded
recursively with b^lambda_(j+1)=(b^lambda_j)^2*b. Subtraction handles signs of
the alternating survival coefficients explicitly. The analytic path-tail
bound is added after the finite-path arithmetic.

## 5. Assemble the matrix certificate

Retain heights 0,...,K and combine all higher heights into one last color *.
The marginals are p_0,...,p_K,p_*=2^{-K-1}. Compute intervals for the retained
cells, then obtain the last column and row from the exact marginals. This
encloses the true aggregated matrix B^(K); no truncated-mixture marginal
identity is assumed.

To choose an explicit nearby R, take interval midpoints and, for every i<j:

- put min(mid_(i,j),mid_(j,i)) units on a two-cycle;
- for j>=i+2, put max(mid_(i,j)-mid_(j,i),0) units on the interval cycle.

All amounts are nonnegative dyadic rationals. Fill the diagonal from the
marginals and check it is nonnegative. The program independently reconstructs
R from the recorded cycles and checks both marginals and cost=D(R).

This is a proposed witness, not an assumption about the sign pattern of the
true matrix. Any mismatch, even if that pattern is false, is charged through

$$E_K=\sum_{i,j}\max\{|R_{ij}-B^-_{ij}|,|R_{ij}-B^+_{ij}|\},$$

which bounds ||R-B^(K)||_1. Let D^-_K be the sum of lower interval endpoints
below the diagonal. The lower bound and the stability lemma imply

$$D^-_K\le s_K\le D(R)+E_K/2.$$

Finally, the repair-limit theorem gives 0<=s-s_K<=2^{-K-2}. Thus

$$\boxed{D^-_K\le s\le D(R)+E_K/2+2^{-K-2}.}$$

At K=32, L=96, and 256 fixed-point bits, the constructed witness has 829
nonzero cycles. The certified L1 matrix-error bound is below 4.04*10^-26,
and the analytic level-tail bound is 2^-34, approximately 5.821*10^-11.
Outward rounding produces the boxed decimal enclosure at the start.

For mu, sum the retained diagonal intervals. The omitted diagonal mass is
between zero and 2^{-K-1}, giving the separate displayed enclosure.

## 6. Reproduction and tests

Standard library only:

```sh
python3 -m repair.repair_certificate --verify > repair/results/repair-certificate.json
```

The result records exact rational endpoints, all matrix-entry intervals,
the explicit rational witness matrix, and its cycle decomposition. It also
records these checks:

- signed interval arithmetic against exact rational calculations;
- 25 finite-path CDF intervals against direct exact rational powers;
- 24 finite-tree mixture identities, whose exact target is 2^-t;
- small explicit witnesses against the independent integer optimal-swap solver;
- overlapping enclosures from different path cutoffs and arithmetic precisions.

These checks validate implementation details and corroborate the formulas;
they do not replace independent review of the mathematical proof.

## 7. What is now established, and what is not

Within the draft's model, s is no longer an unspecified constant: its value is
certifiably about 0.17430058, while mu is about 0.34201809. The asymptotic swap
cost exceeds the ideal mu/2, since not all misplaced elements can be repaired
as disjoint reciprocal pairs. Neither coefficient describes total comparison
time or the constrained problem in which every intermediate state is a heap.

The witness suggests a stronger simplification, s=D(a), with

$$D(a)=\sum_{i\ge1}p_i\,[1-F_i(q_i)].$$

But the present finite certificate does **not** prove that exact identity.
That would require an infinite-level structural argument, for example a proof
of the observed flow-sign pattern at every height. The rigorous result here
is the numerical enclosure, not a claimed elimination of optimization in the
exact definition of s.

The general cycle formulation is established prior work: Yamanaka et al.,
[Swapping Colored Tokens on Graphs](https://arxiv.org/html/1803.06816v1), section 4.4.
A bounded search has not identified a prior evaluation of this particular
uniform-heap coefficient, but absence from search is not proof of novelty.
The concrete contribution under investigation is the heap-specific transport
limit together with its effective, certified repair-cost calculation.
