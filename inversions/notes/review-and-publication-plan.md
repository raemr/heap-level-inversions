# Human review and manuscript decisions

Status: review request sent to Prof. Michael Zlatin on November 30, 2026,
with the pinned reading packet attached. Acceptance and human review are pending.
Source version: `ee7b67bdfd79cdb7b7e0ba6e7c2977ce2239d809` (November 30, 2026).
Track: inversions. Task branch: `inversions/human-review-and-publication`.
Prior review: [PR audit](../../reviews/2026-11-30-pr-audit-639a88c.md), a separate-session AI audit, not human proof review.
The audit and its fixes were merged as PRs #9 and #10. Those merges do not certify any proof.

## Decisions

1. **Level means depth from the root.** Retain the statistic in the track README
   for every complete binary array-heap shape. Depth is the breadth-first row,
   and this preserves the existing interpretation and zero set. A vertex's
   subtree height is a different classification on an incomplete tree.
   Keep the height-based statistic explicitly named `I_height` as a comparison,
   rather than silently changing the observable to remove the oscillation.
2. **Do not promote the three new arguments into the manuscript yet.**
   Keep the TeX/PDF unchanged pending human review and resolution of any gaps.
   The public backgrounder may describe them only as unreviewed author proofs,
   exact finite data or conjectures, as appropriate.
3. **Remove the locker/street address from the backgrounder contact block.**
   Retain the name and academic email. The physical address is unnecessary for
   research correspondence. A source edit is not evidence of live deployment.

Neither leading-mean formula is an exact finite-n identity. For depth the
claimed result is E I(n)=F(alpha_n)n^2+O(n log^2 n); for subtree height the
claimed result is E I_height(n)=cn^2+O(n log^2 n). The latter does not say
E I_height(n)=cn^2 exactly. Both arbitrary-n arguments await human review.

## Human review packet, in priority order

The authoritative source links below are pinned to the source version, so a
review can identify precisely which argument was assessed. The repository is
private; a request must not assume that the recipient can open these links.
Supply the notes privately or arrange access with the reviewer.

### 1. Arbitrary-size leading mean

Source: [incomplete-trees.md, section 1](https://github.com/raemr/heap-level-inversions/blob/ee7b67bdfd79cdb7b7e0ba6e7c2977ce2239d809/inversions/notes/incomplete-trees.md#1-theorem-leading-mean-term).

Model: uniform valid labeling of the complete binary array-heap shape with
n distinct labels; cross-depth inversions. Let H=floor(log2 n),
alpha=(n-2^H+1)/2^H. The claimed theorem, uniformly over n>=2, is

    |E I(n)-F(alpha)n^2| <= C n (log2 n)^2,
    F(alpha)=c+A alpha(1-alpha)/(1+alpha)^2,
    A=1/3-D/2,
    D=sum_{r>=1} 2^(1-2r) Pr(S'_{r-1}<S_r),
    S_r=sum_{k>=r} Exp(2^(k+1)-1).

Request a check of the full/short/spine decomposition, class counts and
four-case algebra; the exponential-clock coupling and conditioning on the
endpoint clock; all four summed coupling errors, particularly (c) and (d);
and uniformity of the implied constant as alpha approaches 0 or 1.
Confirm the nonconstant leading coefficient and the separate height-based
comparison in section 3. Do not assume a variance limit or CLT for arbitrary n.

Dependencies: [uniformity](heapify-uniformity.md),
[limiting mean](limiting-mean.md), and the definition in the track README.
Finite computations support the formulas; they do not establish the uniform
error bound. The worst-case n log n second-order mean remains conjectural.

### 2. Convergence of the perfect-tree mean remainder

Source: [mean-constant-conjecture.md, section 4](https://github.com/raemr/heap-level-inversions/blob/ee7b67bdfd79cdb7b7e0ba6e7c2977ce2239d809/inversions/notes/mean-constant-conjecture.md#4-theorem-2-the-cutoff-limit-exists).
Read Proposition 1 in section 3 first.

The claimed upgrade is

    E I_h=cn^2-beta n+kappa log2 n+C+o(1),
    C=8d-beta-c,
    d=lim_K [4^K(c-c_KK)-(kappa/8)K].

Request a check of the exact reduction, both dominated-convergence arguments,
the uniform bound |tau_K(i,t)|<=C 2^(-i-2t), the derivative-row estimate
imported from [logarithmic-mean.md](logarithmic-mean.md), and Fourier inversion
for convergence of the density derivatives in Step 4. Track scale factors
and signs in the Taylor correction.

A qualitative existence proof does not certify the extrapolated decimal
C~-0.1444306965 and does not prove the observed convergence rate.
Certification of finite C_h and d_K is a separate statement.

### 3. Exact variance method and conditional gamma reduction

Source: [finite-size-variance.md, sections 4 and 6](https://github.com/raemr/heap-level-inversions/blob/ee7b67bdfd79cdb7b7e0ba6e7c2977ce2239d809/inversions/notes/finite-size-variance.md#4-four-token-race-exact-variance-from-oh3-height-index-states).

For section 4, check the endpoint-quadruple bijection including repeated
endpoints, the antichain invariant, the stop/removal multiplicity, and
conditional independence when the two pairs occupy disjoint subtrees.
Verify the factors 1/2 and 1/4 and that height-only states retain enough
information. The O(h^3) count is an arithmetic-operation bound, not a bit
complexity bound; exact rational sizes must be accounted for separately.

For section 6, check the recurrence
Var I_h=2 Var I_(h-1)+X_h, the normalization x_h=X_h/8^h and both directions
of the equivalence between a second-order expansion and convergence of
2^h(x_h-6v). Its limiting coefficient, called beta in that section, is
-2 gamma-6v; it is distinct from the mean coefficient beta.

This is a reduction, not a proof that gamma exists. The O(n^2) variance
remainder, the existence/value of gamma and the fitted finer expansion remain
unproved. Exact finite variances and interval enclosures do not close this gap.
Relevant dependencies: [second-order decomposition](second-order-decomposition.md)
and [variance limit](variance-limit.md).

## What a completed review should record

Ask the reviewer to identify the pinned version, sections actually checked,
dependencies accepted without rechecking, any gaps or counterexamples, and
their conclusion with qualifications. A reply agreeing to look is not a
completed review. Obtain permission before quoting or attributing feedback
publicly. Record human feedback in a new dated review; preserve the AI audit.

## Conditional manuscript plan after review

| Result | Placement if review is satisfactory | Boundary |
|---|---|---|
| Arbitrary-n depth mean | Separate theorem/section extending only the mean | No arbitrary-n variance limit or CLT |
| Mean constant convergence | Strengthen the unit-weight mean theorem and give proof, likely appendix | Decimal C remains numerical until a tail certificate exists |
| Four-token variance method | Computational-method appendix with exact/certified finite data | No gamma theorem inferred from fits |
| Root-level reduction | Replace or supplement the current second-order discussion with an explicitly conditional equivalence | State the remaining convergence obligation |

Before promotion: resolve findings, rewrite self-contained proofs, reconcile
notation (especially the two betas), update citations and evidence labels,
run inversion and paper checks, and rebuild/commit the PDF with the TeX.
Human review does not by itself establish novelty or constitute journal review.

## Reproduction and limits

The pinned AI audit records its independent enumeration and other numerical
checks. Routine commands for the new results are:

    python3 -m inversions.incomplete_trees --verify
    python3 -m inversions.mean_constant_limit --verify
    python3 -m inversions.token_variance --verify

This decision note introduces no new mathematical proof. No review outcome
is claimed. The request status must be updated only after actual delivery,
acceptance and completion, respectively.

Validation of this documentation/site change: all 26 routine inversion checks,
the repository protocol check and artifact validation passed. The backgrounder
source check passed as part of the inversion track. No TeX or mathematical
proof was changed; no fresh paper build or human review is claimed.

