# Prior-art assessment, 2026-11-04

This is a bounded literature check, not a novelty certificate. Search phrases
included cross-level/depth inversions in heaps, random heap variance, weighted
inversions, linear-extension limit laws, and heap-based X+Y selection. Primary papers and author/publisher pages were preferred. A title or abstract match was not treated as a full-paper review.

## What is already established

| Component | Assessment |
|---|---|
| Heap counts via tree hook lengths | Classical; no novelty claim |
| LOH counts product(layer_size!) | Explicit in Pennington et al. |
| Inversions with pair-dependent weights | Established general framework |
| Symmetry actions on inversion statistics | Established general topic |
| Adjacent-rank distance interpretation | Elementary application of known linear-extension facts |
| Dynamic programming over order ideals | Standard method; our level/frontier compression is a specialization |
| O(n+k) top-k on arbitrary X+Y inputs | Already achieved in prior work |
| Uniform frontier choice t_v/N | Immediate hook-formula ratio; not claimed as a new sampling principle |

### Weighted inversions: a particularly relevant older paper

Degenhardt and Milne, *Weighted-Inversion Statistics and Their Symmetry
Groups*, JCTA 90 (2000), 49-103,
[DOI 10.1006/jcta.1999.3019](https://doi.org/10.1006/jcta.1999.3019),
study pair-weighted inversions and transformations preserving that class,
including restrictions to subsets of permutations. In breadth-first vertex
order our statistic has weights 1 for different depths and 0 for equal depths,
restricted to heap-valid permutations. Thus the general definition is already
covered. Their core-group notion need not equal our fixed tree-automorphism
group. Access in this check was limited to the publisher's indexed abstract;
the full publisher page returned 403. No assertion is made about all results
in the full paper or the related 1996 dissertation.

### Forest inversion limit laws: close, but not directly transferable

Billey and Swanson, *The metric space of limit laws for q-hook formulas*,
[arXiv:2010.12701v2](https://arxiv.org/html/2010.12701v2), analyze forest
distributions from the hook quotient [n]_q!/product_v[t_v]_q. Their Section 5
gives limit-law results for those distributions. Our depth-weighted generating
polynomial is not that quotient. For seven nodes it is 48+24q+8q^2, while the
hook quotient has constant coefficient 1 and degree 11. Its variance is
(sum_{j=1}^7 j^2 - (7^2+2*3^2+4*1^2))/12=23/4, versus our 9/20.
Therefore the theorem cannot simply be applied to our random variable. This
does not rule out a decomposition, transformation, or other existing theorem
that yields the same asymptotics.

Hivert and Reiner's
[multivariate inv hook formula](https://www.lri.fr/~hivert/PAPER/qthook.pdf)
is another relevant route. Its rational-function weights and recursively
labelled-forest hypothesis are described in the conversion note. We have not
established a specialization producing our polynomial; absence of such a
specialization in these notes is not evidence that none exists.

## The narrow candidate contribution

Defant, *Proofs of Conjectures about Pattern-Avoiding Linear Extensions*
([2019, full text](https://arxiv.org/html/1905.02309v3)), explicitly uses the
breadth-first reading permutation of a k-ary heap, following Levin, Pudwell,
Riehl and Sandberg. The relation here is exact: I is the BFS permutation's
inversion count minus the sum of within-level inversion counts. Defant studies
pattern avoidance, so the shared framing does not by itself identify the
distribution studied here; it is essential context, not a peripheral citation.

Björner and Wachs, *q-Hook length formulas for forests*, JCTA 52 (1989),
165-187, [DOI](https://doi.org/10.1016/0097-3165(89)90028-9), is now cited
directly. Its publisher and university records were found, but full-text
retrieval returned 403 in this environment. We have read the relevant theorem
statements in Hivert-Reiner and Billey-Swanson; this is still not a substitute
for reading the full 1989 paper, and is recorded as a review limitation.

The defensible object of further originality review is this specific package:

1. The depth-weighted inversion distribution under uniform valid labels on
   fixed perfect binary (and b-ary) trees.
2. An explicit exponential-sum series for its limiting mean density c_b.
3. The subsequent large-branching asymptotic c_b~1/(2b^2).
4. The perfect-binary variance order Theta(n^3), with the detailed resampling
   upper bound and leaf-projection lower bound in sharp-variance-order.md.

No exact prior result for this package was located in this check. That wording
is intentionally weaker than "new", "first", or "publishable". Proof review
and a specialist's assessment of weighted linear-extension statistics are
still needed. The convergence of Var(I)/n^3 and a CLT remain open here.

## X+Y is a separate novelty question

Serang, *Optimally selecting the top k values from X+Y with layer-ordered
heaps*, [PeerJ Computer Science 7:e501](https://pmc.ncbi.nlm.nih.gov/articles/PMC8114817/),
already gives optimal O(n+k) selection and describes a unique-parent
combinatorial heap on X+Y in its Eq. (1), citing Kaplan et al. It also explains
how Frederickson's heap selection gives O(k) work after heap construction.
Consequently skipping a full scan when inputs are already heaps is an existing
idea, and an ordinary priority-queue implementation is a baseline, not a new
algorithm. The [completed experiments](xy-investigation.md) compare four known baselines
and establish invariance of product-heap search counts under subtree symmetries.
They provide no new asymptotic algorithm.

## Review checklist

- Obtain and read the full Degenhardt-Milne paper before claiming a new
  symmetry framework or a new weighted statistic family.
- Compare with additional work on labelled-forest inversion statistics while
  keeping the probability space fixed: heap-valid labels on a fixed shape.
- Have the joint-density determinant step and leaf-projection argument checked
  independently. These are the key steps in the cubic variance proof.
- Separate any practical X+Y benchmark gain from a new asymptotic algorithm.
- Do not infer a CLT from matching variance order or sample histograms.
