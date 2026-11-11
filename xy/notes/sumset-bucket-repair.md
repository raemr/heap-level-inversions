# Bulk repair by ordered value buckets

Status: Expected quadratic sorting under bounded-density assumptions and unit-cost floor.

## Outcome

There is a complete expected O(n^2) algorithm for sorting all n^2 sums under
independent bounded-density inputs of bounded support, **with unit-cost floor
and direct array indexing**. This is a specialization of classical bucket
sorting, with dependence between Cartesian sums explicitly accounted for.
It is not a claimed new algorithm or a solution to arbitrary-real X+Y sorting.

The key lesson for the previous rank investigation is that global rank error
is not a necessary measure of repair cost. A monotone value transformation
can preserve bucket order while its predicted ranks are inaccurate by many
positions. Local crowding, rather than global displacement, controls this
algorithm's work. The additive-projection MSE lower bound does not obstruct it.

## 1. Deterministic correctness and cost

Let N=n^2. Choose a nondecreasing map T from the sum support into [0,1].
Allocate N buckets and put each sum s into bucket

    b(s)=min(N-1, floor(N*T(s))).

Sort each bucket with merge sort and concatenate in increasing bucket order.
If b(s)<b(t), monotonicity forces s<=t. Within-bucket sorting therefore gives
exact global sorting, retaining ties, for every input in the declared support.
An imperfect distribution model can increase bucket loads but cannot damage
correctness if T remains monotone.

Write B_k for the bucket loads. Computing all sums and indices, allocating
buckets and concatenating costs O(N). Repair costs

    O(sum_k B_k log(B_k+1)) <= O(sum_k B_k^2).

Storage is O(N). Merge sort preserves an O(N log(N+1)) worst-case bound,
including when the distribution assumptions fail. The floor is a stronger
operation than a comparison; evaluating the formula for T alone does not
implement bucket location in the comparison model. Using binary searches
among N thresholds instead introduces O(N log N) classification work.

## 2. Dependence-safe expected bound for bounded densities

Suppose all 2n input variables are mutually independent, each has a density
bounded by M, and all sums lie in a known interval [a,a+L]. Identical marginal
distributions are not needed. Take T(s)=(s-a)/L, so each bucket has value width
Delta=L/N (endpoints have probability zero).

For two distinct Cartesian index pairs, choose a variable appearing in the
first sum but not the second. Condition on every other input variable. The
second sum, and hence its bucket, is now fixed. The first sum is a constant
plus the remaining independent variable. Its probability of falling into
that fixed bucket is at most M*Delta. This works for shared-row pairs,
shared-column pairs, and pairs with no endpoint in common.

Using ordered pairs in the occupancy identity gives

    E[sum_k B_k^2]
      = N + sum_(distinct pair indices u,v) Pr(b(S_u)=b(S_v))
      <= N + N(N-1)*ML/N
      = N + ML(N-1).

For fixed M,L this proves expected O(N)=O(n^2) total work. The expectation is
over the input law; the sorting algorithm is deterministic. For independent
Uniform[0,1] inputs, M=1,L=2, giving the bound 3N-2. Sorting the axes first
is unnecessary. A growing density bound or support range must remain in the
cost; this is not a uniform guarantee over all input distributions.

## 3. A sharper occupancy bound using the uniform convolution

For independent iid Uniform[0,1] axes, let T=F be the triangular population
CDF from the projection note. Each of the N buckets has marginal sum
probability exactly 1/N. Two sums with disjoint endpoints are independent,
so their bucket collision probability is 1/N.

For two sums sharing X, let I_k be the kth bucket's interval in sum values,
with length w_k, and let

    q_k(x)=length(I_k intersect [x,x+1]).

Conditional on X=x their collision probability is sum_k q_k(x)^2. Since
q_k(x)<=w_k and E[q_k(X)]=1/N,

    Pr(shared-endpoint collision) <= sum_k w_k/N = 2/N.

The same holds when sharing Y. There are N diagonal ordered pairs,
n^2(n-1)^2 disjoint-endpoint ordered pairs, and 2n^2(n-1) ordered pairs sharing
exactly one endpoint. Therefore

    E[sum_k B_k^2] <= N+(n-1)^2+4(n-1) = 2n^2+2n-3.

This proves expected quadratic sorting in this model without computing the
empirical sumset CDF, correcting ranks, or recovering its degenerate residual.
The difference from iid bucket-sort analysis is the explicit shared-endpoint
calculation; the n^2 sums are not treated as independent observations.

## 4. Scope relative to the open problem

This does not remove the logarithm for arbitrary real inputs in the comparison
model. There are two separate restrictions: the bounded-density random-input
law and the unit-cost floor operation. Removing either needs a new argument.
The previous projection result remains a statistical statement about global
rank prediction. Its order-n residual does not prove that repairing ordered
value buckets costs n^2 log n. The bucket argument demonstrates exactly why
that would be an unjustified inference.

A further computational question is whether suitably small ordered buckets
can be located for arbitrary inputs in O(N) total time using comparisons and
sum identities. Assuming cheap bucket indices would assume the missing work.
An empirical CDF fitted using a full sort is also circular. The present
algorithm uses an explicit population CDF or an explicit affine map only.

## 5. Implementation and verification

`sumset_buckets.py` implements both triangular-CDF and equal-width buckets,
with explicit merge sorting and comparison counters. Fraction-based checks
compare both methods with Cartesian sorting for negative-free axes in [0,1],
including ties and support boundaries. Separate ordered-pair checks verify
the occupancy identity. Floor and bucket allocation counts are recorded.

Run `python3 -m xy.sumset_buckets` to regenerate `xy/results/sumset-buckets.json`.
The seeded continuous-model diagnostics are floating-point pseudorandom
proxies, not proof of the expected bound or timing benchmarks. The analytic
proof uses exact real arithmetic; finite precision is not a numerical-error
certificate for the CDF formula near bucket boundaries.

Classical bucket sorting and distribution transformations are background;
see Cormen, Leiserson, Rivest and Stein, *Introduction to Algorithms*, section
on bucket sort. [Bercea and Even, Upper Tail Analysis of Bucket Sort and Random
Tries (2020)](https://arxiv.org/abs/2002.10499) studies the standard independent
key setting. The elementary dependence calculation above is supplied in full;
no priority or novelty claim is made for this specialization.

The [comparison-only continuation](sumset-comparison-buckets.md) gives an
explicit threshold-classification cost and identifies the two remaining
batching/repair questions. See the [research map](../../inversions/notes/research-map.md) for how
this direction fits the heap and rank-prediction tracks.
