# Does the bounded mean remainder converge?

**Status (November 10, 2026):** Exact algebraic reduction **proved** below; finite-height intervals **certified** from existing rational data; convergence and the proposed value are **conjectural**. This is not an additional theorem of the manuscript.

For the uniformly labelled perfect binary heap of height \(h\), let \(n=2^{h+1}-1\), \(\mu_h=\mathbb E I_h\). The [sharp mean theorem](logarithmic-mean.md) establishes

\[
\mu_h=cn^2-\beta n+\kappa\log_2 n+O(1).
\]

Define the still-bounded, possibly nonconvergent remainder
\[
C_h=\mu_h-cn^2+\beta n-\kappa\log_2 n.
\]

## Numerical observation, not a theorem

The repo's **exact rational** means through \(n=32{,}767\), combined with **certified intervals** for \(c,\beta,\kappa\), give a visibly stabilizing sequence. For orientation, the midpoint of each finite-height enclosure is approximately:

| \(h\) | \(n\) | Midpoint of finite-height enclosure for \(C_h\) |
|---:|---:|---:|
| 9 | 1,023 | -0.143014 |
| 10 | 2,047 | -0.143666 |
| 11 | 4,095 | -0.144020 |
| 12 | 8,191 | -0.144211 |
| 13 | 16,383 | -0.144314 |
| 14 | 32,767 | -0.144369 |

The \(h=14\) enclosure is approximately \([-0.144389,-0.144349]\); therefore the informal conjectural **limit near \(-0.1444\)** is plausible, but the available coefficient bounds do *not* even determine every fourth-decimal rounding of the final finite value, much less the limit. The table is finite evidence only. Increasing \(h\), improving coefficient certificates, and proving convergence are distinct tasks.

**Reproduce:** Run

```sh
python3 -m inversions.mean_constant_probe --verify --json
```

from repository root. The companion [results JSON](../results/mean-constant-probe.json) is produced by this script. The script uses rational summation bounds for \(\log_2 n\); its decimal lower and upper endpoints are rounded *outward*, so each listed finite-height interval is an enclosure (not a confidence interval). Inputs:
[exact finite means](../results/logarithmic-mean.json),
[certified \(c\)](../results/mean-certified.json),
[certified \(\beta\)](../results/mean-correction.json), and
[certified \(\kappa\)](../results/logarithmic-mean.json).

## Exact equivalence: reduce the constant term to one cutoff limit

This reduction follows from **already proved finite-mean identities**, not numerical fitting. Let \(c_{K,K}\) be the finite path-race cutoff coefficient in the [mean correction](mean-correction.md), and put \(\delta_K=c-c_{K,K}\). The exact identity is

\[
\mu_h=cn^2-\beta n-(\beta+c)+T_h,\qquad
T_h=2^{h+2}\sum_{K\ge h}2^K\delta_K.
\]

The existing [logarithmic mean proof](logarithmic-mean.md) gives

\[
\delta_K=\frac{\kappa}{8}K4^{-K}+O(4^{-K}).
\]

Consequently the sequence
\[
d_K=4^K(c-c_{K,K})-\frac{\kappa}{8}K
\]
is **bounded**; convergence is not currently proved.

**Proposition (elementary equivalence).** The following limits exist simultaneously:

\[
C=\lim_{h\to\infty}\left(\mu_h-cn^2+\beta n-\kappa\log_2 n\right),
\qquad
d=\lim_{K\to\infty}d_K.
\]

When they exist,

\[
\boxed{C=8d-\beta-c.}
\]

**Proof.** If \(d_K\to d\), substitute \(\delta_K=4^{-K}((\kappa/8)K+d_K)\) into \(T_h\). Writing \(K=h+j\) yields

\[
T_h=\sum_{j=0}^\infty 2^{2-j}
   \bigl((\kappa/8)(h+j)+d_{h+j}\bigr)
=\kappa(h+1)+8d+o(1),
\]
using \(\sum_{j\ge0}2^{-j}=2\), \(\sum_{j\ge0}j2^{-j}=2\), and boundedness of \(d_K\). Since \(\log_2 n=h+1+o(1)\), the limit of \(C_h\) is \(8d-\beta-c\).

Conversely, if \(C_h\to C\), the exact identity implies \(T_h-\kappa(h+1)\to C+\beta+c\). Subtracting adjacent tails gives
\[
T_h-\tfrac12T_{h+1}=4^{h+1}\delta_h.
\]
Therefore \(4^h\delta_h-(\kappa/8)h\to (C+\beta+c)/8\), proving \(d_K\to d\) and the relation. \(\square\)

This identifies a **concrete proof target**: sharpen the \(O(4^{-K})\) cutoff error into a convergent coefficient \(4^{-K}(d+o(1))\). The summability of the derivative-row error in the existing logarithmic mean argument is promising, but **does not alone control every \(O(4^{-K})\) contribution** (including omitted rows and smoothing remainder). No stronger conclusion is justified yet.

## Research next steps

1. Isolate each contribution to \(d_K\), including omitted endpoint rows and the second-order smoothing error, and prove a limit (ideally with effective tail bounds).
2. Improve certified \(c\) and \(\beta\) enclosures and check \(d_K\) itself at larger cutoffs, in addition to \(C_h\). A visual trend is not a proof.
3. If \(d\) can be expressed by convergent sums/integrals, certify \(C=8d-\beta-c\). Only then promote a constant term to the main manuscript.

**Source/provenance:** This note records the November 10 conversation's numerical check and independently derived exact reduction, with status separated by claim. It does not assert an external novelty claim, a publication result, or a theorem proving the conjectured value.
