# Classical tree inversions versus cross-level inversions in random heaps

Literature audit: November 10, 2026. This is a **direct comparison of two prior papers**, not a certificate that the heap-specific results are original.

## Definitions and probability spaces

Let \(T\) be a fixed rooted tree and \(A:V(T)\to[n]\) a bijection. Write \(u\prec v\) if \(u\) is a proper ancestor of \(v\), and \(d(u)\) for depth.

**Classical tree inversions** (Panholzer–Seitz; Cai–Holmgren–Janson–Johansson–Skerman) are
\[
J(T,A)=\sum_{u\prec v}{\bf1}\{A(u)>A(v)\}.
\]
Cai et al. take \(T\) fixed or random and, conditional on \(T\), choose \(A\) uniformly among *all* \(n!\) bijections. Panholzer–Seitz study the same statistic in simply generated families of *random tree shapes* equipped with unrestricted labels.

**Our cross-level inversions** are
\[
I(T,A)=\sum_{d(u)<d(v)}{\bf1}\{A(u)>A(v)\},
\qquad A\sim\mathrm{Uniform}(\mathcal L(T)),
\]
where \(\mathcal L(T)\) is the set of increasing/heap-valid labelings of the **fixed perfect binary tree**. This includes comparable and incomparable pairs in the summation, but comparable pairs never contribute. We also study height-pair weights.

Every \(A\in\mathcal L(T)\) has \(J(T,A)=0\) identically, while \(I(T,A)\) can be positive. In the uniform-unrestricted-labeling model,
\[
\mathcal L(T)=\{A:J(T,A)=0\},
\]
so our sampling law is the classical sampling law **conditioned on \(J=0\)**, but our observable \(I\) is not \(J\). No formula for the marginal law of \(J\) determines the conditional law of \(I\) without joint information.

The ordinary BFS-reading permutation inversion count is a third quantity:
\[
\operatorname{inv}(\mathrm{BFS}(A))=I(T,A)+
 \sum_{\ell}\operatorname{inv}(\mathrm{BFS}(A)|_{\text{level }\ell}).
\]
This identity is not a \(q\)-hook quotient identity.

## Direct theorem comparison

| Source | Model and statistic | Results relevant to the comparison | Direct implication for our \(I\)? |
|---|---|---|---|
| Panholzer–Seitz, *Ann. Comb.* 16 (2012), 847–870 | Classical ancestor–descendant inversions on random simply generated labelled trees (including random binary-tree families), not a fixed complete binary heap. | After normalization by \(n^{3/2}\), total classical inversions have an Airy limit under their assumptions. They also study inversions induced by the node with label \(j\), including Rayleigh-type limits. | No: both the observable and the tree/label sampling differ. Their \(q=0\) increasing trees explain the heap constraint but do not give our cross-level law. |
| Cai et al., *Combin. Probab. Comput.* 28 (2019), 335–364 | Classical ancestor–descendant inversions, with uniform unrestricted labelings conditional on the tree. Includes fixed complete \(b\)-ary shapes. | Lemma 1.1 gives a sum of independent discrete uniforms indexed by subtree sizes; Theorem 1.2 provides cumulants from common-ancestor counts; Theorem 1.6 gives a fixed-tree limit criterion; Theorem 1.11 gives a non-Gaussian \(n\)-scale limit for complete \(b\)-ary shapes. | No: on any valid heap their observable is exactly zero, and their limit concerns unconditional random labelings. |
| Current heap manuscript | Cross-depth, incomparable-pair inversions under **uniform increasing labelings of a fixed perfect binary tree**. | Claims \(\mathbb EI=cn^2-\beta n+\kappa\log_2n+O(1)\), \(\operatorname{Var}(I)\sim vn^3\) and a Gaussian limit, with weighted versions and coefficient refinements. | Separate statistic and conditioning; cannot infer novelty beyond the two cited papers. |

The contrast in scaling should not be used *alone* as an originality argument. For Cai et al. on a fixed complete \(b\)-ary tree, \(\mathbb EJ=\tfrac12\sum_v d(v)=\Theta(n\log n)\) and
\[
 \operatorname{Var}(J)=\frac{\sum_v |T_v|^2-n}{12}=\Theta(n^2).
\]
Their complete-tree limit is a sum of independent centered uniforms at scale \(n\), rather than our claimed \(n^{3/2}\)-scale Gaussian law. For a binary tree it takes the form
\[
 (J-\mathbb EJ)/n\ \Rightarrow\
 \sum_{d\ge0}2^{-d}\sum_{j=1}^{2^d}U_{d,j},
 \quad U_{d,j}\stackrel{\mathrm{iid}}{\sim}\operatorname{Unif}[-1/2,1/2].
\]

### Exact seven-vertex sanity check

For the perfect seven-vertex tree, under unrestricted random labels, the classical count has
\[
 \mathbb EJ=5,\qquad \operatorname{Var}(J)=(7^2+2\cdot3^2+4\cdot1^2-7)/12=16/3.
\]
Under uniform heap-valid labels, \(J=0\) identically, but the cross-level polynomial is
\[
 P_7(q)=48+24q+8q^2,\quad
 \mathbb EI=1/2,\quad \operatorname{Var}(I)=9/20.
\]
This is a concrete mismatch in both observables and probability spaces.

## Claim-by-claim consequence for priority

- **Definition and sample space:** Not the statistic of either prior paper. The definition alone is not an originality claim: weighted inversion statistics and uniform linear extensions have their own literature.
- **Quadratic mean and cubic variance:** Not covered by the cited complete-tree inversion theorem; whether analogous statements are elsewhere known remains open.
- **Explicit constants, \(q\)-series, logarithmic mean correction:** Not stated in either cited work for this conditional cross-level observable. This is a *bounded negative comparison*, not proof of priority.
- **Gaussian limit and weighted version:** Not provided by these papers for our observable. However, the additive-projection Gaussian step in our proof is already covered by the BMC theorem checked in [branching-literature.md](branching-literature.md). Only the statistic-specific reduction and refinements remain candidate contributions.
- **Full bounded signed-weight positivity:** No matching result found in these two papers. Requires broader linear-extension/branching-U-statistic comparison and independent proof review.
- **Algorithmic consequence:** None follows from the inversion asymptotics.

## References checked

1. A. Panholzer and G. Seitz, “Limiting Distributions for the Number of Inversions in Labelled Tree Families,” *Annals of Combinatorics* **16** (2012), 847–870. [DOI](https://doi.org/10.1007/s00026-012-0164-3); [open preprint](https://arxiv.org/abs/1101.4790). Especially introduction and results on total/local inversions.
2. X. S. Cai, C. Holmgren, S. Janson, T. Johansson, and F. Skerman, “Inversions in Split Trees and Conditional Galton–Watson Trees,” *Combinatorics, Probability and Computing* **28** (2019), 335–364. [DOI](https://doi.org/10.1017/S0963548318000512); [open preprint](https://arxiv.org/abs/1709.00216). Especially §1.1, Lemma 1.1, Theorems 1.2, 1.6 and 1.11.
3. The [novelty assessment](novelty-assessment.md), [definitions](definitions-and-recurrence.md), and [BMC comparison](branching-literature.md) explain the remaining adjacent-prior-art questions.

**Cautious manuscript language:** “Classical tree inversions count violated ancestor–descendant comparisons under unrestricted labelings. In a valid min-heap this count vanishes, whereas we measure depth-disorder among incomparable vertices under a uniformly chosen increasing labeling. Consequently the classical complete-tree inversion limits do not directly apply to our observable. We do not claim that this distinction alone establishes priority over the broader linear-extension and branching-statistics literature.”
