# Novelty assessment: what the contribution could actually be

**November 10, 2026 literature update.** The two classical tree-inversion
papers that must be cited are Panholzer--Seitz (2012) and Cai et al. (2019).
Their observable counts reversed ancestor--descendant pairs under unrestricted
labels; it vanishes identically on every valid min-heap. Our observable instead
counts cross-depth incomparable-pair reversals under uniformly chosen valid
heap labels. Cai et al.'s complete $b$-ary theorem concerns a different
$n$-scale, non-Gaussian statistic. See the [explicit definitions, theorem,
conditioning, and seven-node comparison](tree-inversion-comparison.md).
The different model rules out direct subsumption by those two theorems,
**not** possible prior results elsewhere. The BMC caveat below still applies.

Assessment as of 2026-11-04: this is a candidate **small probabilistic-combinatorics
contribution**, not a new heap data structure, symmetry theory, or selection
algorithm. The additive Gaussian step is now explicitly covered by an existing
bifurcating Markov chain theorem; the hypothesis check is in the
[BMC comparison](branching-literature.md). The narrower candidates are the
heap pair-to-additive reduction, the logarithmic mean coefficient, strict
positivity for every nonzero bounded real array, and effective coefficient
formulas. No exact prior match for those refinements has been established.
That leaves priority open, rather than establishing novelty or publishability.

## Claim-by-claim verdict

| Claim | Originality assessment | Weight in a research paper |
|---|---|---|
| Heap count, LOH count, uniform frontier generator | Classical or immediate from classical formulas | Background only |
| BFS reading of a heap as a permutation | Explicit in Levin et al. (2016), then Defant (2019) | Background only |
| Cross-level inversions as pair-weighted inversions | A specialization of an established framework | Definition, not a new framework |
| Tree swaps preserve the statistic; orbit divisibility | Direct group-action observation | Short preliminary observation |
| Adjacent-rank distance equals I | Ordinary inversion distance; heap validity adds no obstruction | One sentence, not motivation |
| Exact frontier recurrence and joint-race computation | Standard methods specialized to this law | Reproducibility and supporting machinery |
| E[I]=Theta(n^2) | Weak and readily expected | Do not headline it |
| Explicit c and beta, q-series, logarithmic correction kappa, and certificates | Plausible statistic-specific result; product expansion uses standard partial fractions | Supporting theorem and effective calculation |
| Var(I)=Theta(n^3) | Plausible statistic-specific result, proved with standard tools | Useful intermediate theorem |
| Var(I)/n^3 -> v>0 and CLT | Additive Gaussianity is covered by BMC theory; the heap-specific linearization needs its own proof | Present as a model-specific theorem, not a new branching CLT |
| Fixed bounded real weights and joint limits | CLT extension is routine once the reduction holds; positivity iff nonzero uses a separate Dirichlet-series argument | Emphasize the exact nondegeneracy criterion, not weighted terminology |
| Nonoptimal quantitative Gaussian rate | Standard Berry-Esseen plus explicit block estimates | Useful error control; no optimal-rate claim |
| Large-b limit b^2 c_b -> 1/2 | Straightforward dominant-pair asymptotic | Secondary corollary |
| Symmetry-based X+Y speedup | No speedup found; exact invariance for the tested search model | Negative conclusion, not an algorithms contribution |

The potential contribution is the theorem, not the fact that the named tools
were combined. In particular, Efron-Stein, hypoexponential partial fractions,
and Hoeffding projections are standard. The work specific to this statistic is
identifying the path law, controlling the upper-clock residual, and proving the
uniform block approximation that allows classical projection theory to apply.

## The closest prior work and what was actually checked

**Heap permutations.** Levin, Pudwell, Riehl and Sandberg,
[Pattern avoidance in k-ary heaps](https://ajc.maths.uq.edu.au/pdf/64/ajc_v64_p120.pdf),
Australas. J. Combin. 64 (2016), 120-139: the original paper's introduction,
BFS definition and counting setup were inspected directly. Defant,
[Proofs of Conjectures about Pattern-Avoiding Linear Extensions](https://arxiv.org/html/1905.02309v3)
(2019), uses the same heap-to-permutation framing. Our I equals its ordinary
BFS inversion count minus within-level inversions. Their stated enumeration
problems concern pattern avoidance; those results do not supply the mean and
fluctuation law derived here.

**Weighted inversions and symmetry.** Degenhardt and Milne,
[Weighted-Inversion Statistics and Their Symmetry Groups](https://doi.org/10.1006/jcta.1999.3019),
JCTA 90 (2000), 49-103, explicitly covers pair weights and restrictions to
subsets of permutations. The journal abstract was accessible, but not its full
text. The [full 1996 dissertation](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1487941504293867&disposition=inline)
was subsequently retrieved; its abstract, introduction, contents, and Section
6.1.3 were read. It studies transformations preserving the class of weighted
statistics. Section 6.1.3 discusses labelled forests as future work, using a
different forest-inversion definition. This establishes substantial prior
framework, but the inspected sections do not furnish our uniform-heap limit
law. This was targeted reading, not a full 115-page proof audit.

**Forest q-hook laws.** Björner and Wachs,
[q-Hook length formulas for forests](https://doi.org/10.1016/0097-3165(89)90028-9),
JCTA 52 (1989), 165-187, is the essential original source; full-text retrieval
remains blocked. Its relevant theorem statements were checked in Hivert-Reiner
and Billey-Swanson. The [Hivert-Reiner multivariate formula](https://www.lri.fr/~hivert/PAPER/qthook.pdf)
uses rational-function weights and recursively labelled forests. BFS labelling
fails the subtree-interval condition. In particular BFS total inversions are
not the q-hook statistic: their degrees at seven nodes are 9 and 11, respectively.
The identity I = BFS total inversions minus within-level inversions is valid,
but it is not a subtraction identity involving the q-hook statistic. The
exhaustive [convention check](../inversion_conventions.py) keeps these three
quantities separate.

Billey and Swanson,
[The metric space of limit laws for q-hook formulas](https://arxiv.org/html/2010.12701v2),
has genuinely nearby forest limit theorems. The introduction and Section 5.1
were checked. Their q-hook distribution is not ours: at n=7 our polynomial is
48+24q+8q^2, with variance 9/20, whereas the hook quotient has constant term 1,
degree 11, and variance 23/4. Consequently that theorem does not directly prove
our CLT. This mismatch rules out the direct application, not every possible
transformation or more general theorem elsewhere.

**Bifurcating Markov chains and branching particles.** The pointwise theorem
of [Bitseki Penda and Delmas](https://arxiv.org/pdf/2012.04741), Theorem 3.1,
applies to the additive projection after the homogeneous sequence-state
embedding in the [comparison note](branching-literature.md). That note verifies
its structural and geometric-ergodicity assumptions, with contraction 1/2,
and proves the remaining L2 reduction from the heap pair statistic. This is
positive coverage by prior theory, not a negative keyword search. Guyon's BMC
CLTs, Adamczak-Milos's branching U-statistics, and Biggins's branching random
walk results supply the broader context; the comparison records exactly which
statements were inspected and which full texts were unavailable.

**Floyd construction and the sampling law.** Doberkat (1984), *An Average Case
Analysis of Floyd's Algorithm to Construct Heaps*, p. 115, explicitly states
that standard bottom-up construction preserves uniformity, attributing this
to Knuth. The indexed primary text was read; direct PDF retrieval was blocked.
The [equal-fiber proof](heapify-uniformity.md) makes the relation self-contained.
Our previous distinction between this construction's output law and uniform
heaps was incorrect. Its construction-cost mean is a different observable
from the residual inversion count studied here.

**Probability machinery.** The new proof reduces to the classical first
projection of a bounded order-two U-statistic. Hoeffding (1948),
[A Class of Statistics with Asymptotically Normal Distribution](https://doi.org/10.1214/aoms/1177730196),
is the attribution, not a competing claim to a new projection method. The new
note supplies the decomposition explicitly; publisher full text was blocked.

**X+Y.** [Serang (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8114817/)
already achieves O(n+k) selection, and describes O(k) selection on prepared
heaps using earlier work. The completed selection comparison
compares four known baselines and proves subtree-symmetry invariance of
product-heap best-first work. No stronger algorithmic claim remains.

## Why the result might matter, and its limits

This statistic measures disagreement between the labels' total order and the
tree's depth order after ancestor constraints have been imposed. Its relevance
is internal to random linear extensions: it provides an explicit fluctuation
law for a depth-weighted statistic not directly given by the familiar q-hook
quotient. That is a legitimate mathematical question. It does not establish
that heap users need the statistic or that it predicts an algorithm's runtime.

The quadratic order of the mean, routine counting, and symmetry facts would
make a thin story. The logarithmic correction and the exact signed-weight
nondegeneracy criterion are more specific findings. The Gaussian conclusion
by itself carries less novelty weight now that its additive part is covered
by an existing theorem. A short specialist note could focus on the reduction
and these refinements, subject to a closer literature comparison and external
proof review. Mathematical interest here is in an explicit rank/depth
statistic of uniform linear extensions; no practical application is established.

## What would change this verdict

1. A prior branching U-statistic or linear-extension theorem that supplies the
   heap-specific reduction would further demote the CLT portion to an application.
   The current BMC comparison establishes coverage of the additive part only.
2. A matching logarithmic mean asymptotic or full signed-weight positivity
   result would change the priority assessment of the most specific refinements.
3. Independent review should focus on the density expansion in the sharp mean
   proof, the absolutely convergent Dirichlet series, and the uniform block
   approximation, rather than on numerical agreement alone.
4. Direct examination of the unavailable Björner-Wachs and Degenhardt-Milne
   articles and a specialist's citation trail remain necessary before any
   claim of being "new" or "first."

The bounded-weight extension is not a second independent major discovery:
uniform estimates and Cramer-Wold give most of it. Its stronger positivity
statement applies to all nonzero bounded real arrays, including signed ones,
and makes the joint covariance nonsingular exactly for linearly independent
arrays. The [quantitative bound](quantitative-clt.md) is a coarse corollary,
not a new normal-approximation method.

Search scope includes random-heap inversions, weighted linear extensions,
forest q-hook laws, BMC additive limits, and branching U-statistics. This is a
bounded review with explicitly recorded access limits, not a certificate of
absence from the literature. The older assessment that no relevant general
CLT had been identified is superseded by the BMC application above.
