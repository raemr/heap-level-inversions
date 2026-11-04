# Novelty assessment: what the contribution could actually be

Assessment as of 2026-11-04: this is a plausible **small probabilistic-combinatorics
contribution**, not a new heap data structure, symmetry theory, or selection
algorithm. The strongest candidate is now the limit theorem for this particular
statistic under uniform valid labels on perfect binary trees. An exact prior
match has not been located. That is a concrete candidate worth specialist review,
not an established priority claim or a publication verdict.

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
| Explicit limiting c, q-series, linear mean correction, and certified enclosure | Plausible statistic-specific result; product expansion uses standard partial fractions | Supporting theorem and effective calculation |
| Var(I)=Theta(n^3) | Plausible statistic-specific result, proved with standard tools | Useful intermediate theorem |
| Var(I)/n^3 -> v>0, certified coefficient, and CLT | Strongest candidate result; new proof in this revision needs separate review | The potential main theorem |
| Fixed bounded height weights and finite-dimensional joint CLTs | A direct extension of the same proof, with a useful nondegeneracy criterion | Broadens the main theorem; not a new general weighted-inversion framework |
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
fails the subtree-interval condition; no specialization producing our statistic
has been established.

Billey and Swanson,
[The metric space of limit laws for q-hook formulas](https://arxiv.org/html/2010.12701v2),
has genuinely nearby forest limit theorems. The introduction and Section 5.1
were checked. Their q-hook distribution is not ours: at n=7 our polynomial is
48+24q+8q^2, with variance 9/20, whereas the hook quotient has constant term 1,
degree 11, and variance 23/4. Consequently that theorem does not directly prove
our CLT. This mismatch rules out the direct application, not every possible
transformation or more general theorem elsewhere.

**Probability machinery.** The new proof reduces to the classical first
projection of a bounded order-two U-statistic. Hoeffding (1948),
[A Class of Statistics with Asymptotically Normal Distribution](https://doi.org/10.1214/aoms/1177730196),
is the attribution, not a competing claim to a new projection method. The new
note supplies the decomposition explicitly; publisher full text was blocked.

**X+Y.** [Serang (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8114817/)
already achieves O(n+k) selection, and describes O(k) selection on prepared
heaps using earlier work. The completed [investigation](xy-investigation.md)
compares four known baselines and proves subtree-symmetry invariance of
product-heap best-first work. No stronger algorithmic claim remains.

## Why the result might matter, and its limits

This statistic measures disagreement between the labels' total order and the
tree's depth order after ancestor constraints have been imposed. Its relevance
is internal to random linear extensions: it provides an explicit fluctuation
law for a depth-weighted statistic not directly given by the familiar q-hook
quotient. That is a legitimate mathematical question. It does not establish
that heap users need the statistic or that it predicts an algorithm's runtime.

The mean alone, together with routine counting and symmetry facts, would make
this a thin research story. A correct variance formula and CLT make it a more
coherent candidate for a short specialist note. Breadth would improve if the
block argument extended to a useful class of depth weights or incomplete trees;
no such generalization is claimed yet. Difficulty, originality, and importance
are different: a theorem can be new and still modest.

## What would change this verdict

1. A theorem on weighted random linear extensions that directly implies this
   law would demote it to an example/application. Comparing hypotheses matters
   more than whether the words "cross-level inversions" occur in a search.
2. Independent review of the uniform O_K(n log n) block approximation is the
   immediate mathematical priority. An internal audit and interval certification
   have since been added, but do not replace that review. The review of earlier commits did not
   cover this new proof.
3. Direct examination of the unavailable Björner-Wachs and Degenhardt-Milne
   articles, plus a specialist's citation trail, remains necessary before
   writing "new" or "first" in a paper.

Search scope included random-heap inversion variance, depth/level-weighted
linear-extension statistics, weighted inversions and symmetry, forest inversion
limit laws, and their cited sources. No exact matching theorem was found in
this bounded check. We have enough evidence to identify the narrow claim to
review, but not to certify absence from the literature.

## Weighted extension: scope of the added claim

The [weighted theorem](weighted-limit.md) makes the candidate contribution a
family of fluctuation laws on perfect binary tree posets. Its nonnegative-weight
positivity proof uses the least participating height. The extension is not a
second independent major discovery: most estimates follow by multiplying bounds
by the sup norm of the weights, followed by Cramer-Wold.

A further search on 2026-11-04 targeted weighted inversions and CLTs for linear
extensions, random heaps, and tree-indexed U-statistics. No direct theorem was
identified that supplies this law. Search results about weighted *sampling laws*
for linear extensions do not address weights in the observable under a uniform
law. This limited negative search is not evidence of priority. The main unresolved
literature question for an expert is whether a more general dependent-pair or
forest theorem already implies the block limit with little additional work.
