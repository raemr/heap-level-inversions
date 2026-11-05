# Focused questions for mathematical review

## Object and candidate result

A uniformly chosen increasing labeling of the perfect binary tree of height h
has n=2^(h+1)-1 vertices. Count pairs whose label order disagrees with their
depth order, excluding pairs at equal depths. More generally assign a fixed
bounded real weight w_rs to a pair with endpoint heights r>s above the leaves.
The sampling law is uniform over valid labelings. Standard Floyd bottom-up
construction on a uniform random permutation has this same law; a previous
draft incorrectly distinguished the two.

The manuscript derives E[I_h(w)]=c(w)n^2-beta(w)n+O(log n), a cubic variance
limit, and joint Gaussian limits. For unit weights the remainder is
kappa*log_2(n)+O(1), with kappa=(2/3)*integral rho^2>0. Every nonzero bounded
real array has strictly positive limiting variance. A monotone block-variance
series has an O(4^(-K)) tail and a directed-rounding certificate. A nonoptimal
Kolmogorov error O_w(n^(-1/9)(log n)^(4/9)) follows from the block estimates.

## Priority questions

1. **What remains beyond existing theory?** The BMC appendix gives a homogeneous
   embedding and checks Bitseki Penda-Delmas Theorem 3.1 for the additive
   projection. Does prior branching U-statistic or linear-extension work also
   imply the heap-specific L2 reduction or the explicit refinements? The
   seven-node q-hook mismatch only rules out a direct identification of
   distributions. BFS total inversions are themselves different from that
   q-hook statistic.
2. **Sharp mean.** Check the uniform density-derivative estimates, the summable
   scaled-density error, and the telescoping identity giving
   kappa=(2/3)*integral rho^2. The post-logarithmic remainder is bounded;
   convergence to a constant is not proved.
3. **Signed-weight positivity.** At the least participating height, is the
   Dirichlet expansion absolutely convergent with the claimed first nonzero
   coefficient? This gives positivity iff the array is nonzero and joint
   nonsingularity iff the arrays are linearly independent.
4. **Block and tail estimates.** Check the uniform conditioning in the block
   approximation lemma and the derivative-covariance cancellation in the
   geometric-tail section. The quantitative subsection retains explicit K
   dependence before choosing a growing block size.
5. **Open variance correction.** The appendix reduces the desired second-order
   expansion to convergence of 2a_h+b_h for the quadratic residual. Is a
   cumulant or tree-indexed empirical-measure argument likely to establish it?

## What is and is not being claimed

The definitions, uniform generator, tree hook count, Efron-Stein inequality,
and Hoeffding projection are classical. The additive Gaussian step is covered by existing BMC theory. The weighted version largely extends
the same proof by uniform bounds and Cramer-Wold. No new heap data structure
or symmetry theory is claimed. Novelty and publication suitability
remain questions for a specialist, rather than conclusions of a search.

The second-order coefficient gamma is not proved to exist and is not certified
numerically. The new finite-height residual values are certified intervals;
their apparent convergence is only evidence.

## Verification material

The repository README has the complete reproduction list. In particular:

- exact heap/frontier/race comparisons check finite means and variances;
- independent pair-Laplace and recursive-subtree formulas check block variances;
- the q-series is evaluated end to end and checked against a positive-race enclosure;
- the weighted examples include positive, signed, zero, and delayed signed arrays;
- a separate exhaustive check distinguishes BFS, cross-level, and q-hook polynomials;
- the logarithmic coefficient has a finite-density integral certificate;
- a full frontier process checks the new tilted-pair covariance at seven nodes;
- exact 511-node variance agrees between frontier and marked-path-orbit methods.

These checks establish numerical and implementation consistency, not the
asymptotic proof. The request is for an initial assessment and, if appropriate,
a referral to a specialist; it does not presume a full referee report.

## Review provenance and next gate

The authoring and adversarial-review sessions are instances of the same AI
model: their checks can be independent of the original code and arguments,
but not of shared blind spots, so a human mathematical reader remains necessary
before submission.

The numbered ledger records the checks at their original commits; it is not
external human review. Author self-checks belong in reproduction notes and do
not receive an independent-pass number. The next independent pass number must
be taken from the current ledger, and its reviewed commit must be tagged.

This revision is prepared for a front-to-back submission review of the rebuilt
PDF. That review should match every theorem to its proof, every numerical
constant to its certificate or uncertified label, and every prior-work claim
to its source; it should also check proof readability, the abstract, open
questions and bibliography, and rerun the README commands and PDF build at
the reviewed commit. It has not yet occurred. After that pass, a human reader
should assess both correctness and readability before a submission decision.

### Author reproduction checks for this revision

The manuscript edit expands Lemma 4 into its four error sources and explicitly
counts unordered pairs. Its constants and conclusions are unchanged. The
motivation now distinguishes pair disorder from construction runtime, and the
block-height-4 ratio is explicitly an uncertified numerical illustration.
The open-question discussion and second-order appendix have been shortened;
no second-order limit is claimed. Historical Monte Carlo tables are omitted
from the research presentation. Floyd's original algorithm reference has been
added alongside Doberkat's analysis.

The PDF was rendered for visual inspection, and its second build was checked
for byte equality and LaTeX warnings. The full README command set is the
reproduction gate. These checks belong to the authoring session and are not
an independent pass; the numbered submission review and human read remain
outstanding.

Bibliography checks used the Doberkat publisher record
(https://www.sciencedirect.com/science/article/pii/S0019995884800534),
ACM's Floyd bibliography (https://amturing.acm.org/p3-knuth.pdf),
the BMC authors' publication list
(https://cermics.gitlab.enpc.fr/delmas/publications.html) and the cited arXiv
version (https://arxiv.org/abs/2012.04741), and DLMF's Euler identity
(https://dlmf.nist.gov/17.5.E1). This is a focused citation check, not a new
novelty assessment or a substitute for the requested submission review.
