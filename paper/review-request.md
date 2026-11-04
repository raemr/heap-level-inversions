# Focused questions for mathematical review

## Object and candidate result

A uniformly chosen increasing labeling of the perfect binary tree of height h
has n=2^(h+1)-1 vertices. Count pairs whose label order disagrees with their
depth order, excluding pairs at equal depths. More generally assign a fixed
bounded real weight w_rs to a pair with endpoint heights r>s above the leaves.
The sampling law is uniform over valid labelings, not random-array heapify.

The manuscript derives E[I_h(w)]=c(w)n^2-beta(w)n+O((log n)^2), a cubic
variance limit, and finite-dimensional Gaussian limits. For nonnegative nonzero
weights, its limiting variance is strictly positive. A monotone block-variance
series has a proved O(4^(-K)) tail, enabling a directed-rounding certificate.

## Priority questions

1. **Prior theorem or genuinely additional work?** Does a theorem on weighted
   inversions of linear extensions, forest functionals, or dependent
   U-statistics imply this result directly? The nearest sources located are
   Degenhardt-Milne, Björner-Wachs, and Billey-Swanson. The ordinary forest
   q-hook distribution is different already at seven nodes. That rules out
   a direct identification, not a more general theorem or transformation.
2. **Block approximation (paper Lemma 4).** Is conditioning on all bottom clocks
   compatible with the asserted uniform O_K(nh) error for replacing upper
   paths by independent infinite shifts? The sibling-block exception is
   bounded separately. This is the step enabling the classical iid projection CLT.
3. **Geometric tail (Section 6).** Check the derivative-covariance sum and the
   cancellation of E[D_K] when both endpoint heights are at most K. This is
   the analytic ingredient behind the narrow variance certificate.
4. **Positivity (Section 5.1).** For a nonnegative nonzero array, taking its least
   participating height makes that block projection a nonconstant root-only
   function. Does this establish nondegeneracy with the stated infinite-array
   scope? Signed arrays are allowed to be degenerate.
5. **Next problem (Section 8).** The desired second-order variance expansion is
   equivalent to convergence of 2a_h+b_h for the explicit quadratic residual.
   Is a cumulant, martingale, or tree-indexed empirical-measure argument likely
   to prove this, or is the observed finite-size convergence misleading?

## What is and is not being claimed

The definitions, uniform generator, tree hook count, Efron-Stein inequality,
and Hoeffding projection are classical. The weighted version largely extends
the same proof by uniform bounds and Cramer-Wold. No heap data structure,
symmetry theory, or X+Y speedup is claimed. Novelty and publication suitability
remain questions for a specialist, rather than conclusions of a search.

The second-order coefficient gamma is not proved to exist and is not certified
numerically. The new finite-height residual values are certified intervals;
their apparent convergence is only evidence.

## Verification material

The repository README has the complete reproduction list. In particular:

- exact heap/frontier/race comparisons check finite means and variances;
- independent pair-Laplace and recursive-subtree formulas check block variances;
- the q-series is evaluated end to end and checked against a positive-race enclosure;
- the weighted examples include positive, signed, and zero arrays;
- a full frontier process checks the new tilted-pair covariance at seven nodes;
- exact 511-node variance agrees between frontier and marked-path-orbit methods.

These checks establish numerical and implementation consistency, not the
asymptotic proof. The request is for an initial assessment and, if appropriate,
a referral to a specialist; it does not presume a full referee report.
