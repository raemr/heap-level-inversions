# Reviewer proposal P1: an exact characterization of the repair excess

| | |
|---|---|
| Status | Reviewer proposal, not a review pass and not a result of the project. Theorem with proof below; empirically checked against an exact optimizer on 5,866 sampled heaps at heights 8 to 14 with no disagreement. Awaits the author's independent check. |
| Written | 2026-11-05, during the overnight run after pass 13 |
| Depends on | `notes/repair-localization.md` Section 1 (cancellation preserves the optimal excess) and `notes/transport-sign.md` Section 3 (a balanced matrix with no long downward edge and no reciprocal pair decomposes into interval cycles) on branch research/loh-repair-proof-audit at 6abc322 |
| Code | `loh_special_cycle_excess` in `review_checks.py`; scratch search in the session scratchpad |

## 1. Statement

Let A be a balanced nonnegative integer matrix on ordered colors 0..q−1 with the diagonal ignored, and let A' be A after reciprocal cancellation (A'_ij = max(A_ij − A_ji, 0)). Call each unit of A'_ji with j ≥ i+2 a **bad unit**; every other edge of A' (upward edges of any rise, adjacent downward edges) is **good**. Let β be the number of bad units.

**Theorem.** The excess E(A) = S(A) − D(A) equals

    min over W of  Σ_{c ∈ W} (up(c) − 1),

where W ranges over multisets of simple directed cycles of A' such that every cycle in W contains at least one bad unit, the bad units are covered exactly once in total, and the good edges used by W do not exceed their multiplicities in A'. Here up(c) is the number of upward edges of c.

In words: the optimal cost is D plus the cheapest way to thread the bad units through simple cycles, and everything else is free.

## 2. Proof

E(A) = E(A') by the cancellation lemma of repair-localization Section 1.

(≥) Take an optimal decomposition of A' into simple cycles. Let W be the cycles that contain a bad unit; they cover the bad units exactly once since the decomposition uses every edge once. Every cycle has excess up(c) − 1 ≥ 0, so E(A') = Σ_all (up − 1) ≥ Σ_W (up − 1) ≥ the minimum.

(≤) Fix any admissible W. The remainder A' − W is balanced and nonnegative, contains no long downward edge (all bad units are in W), and contains no reciprocal pair (it is a sub-multiset of A', which has none). At every cut k the upward flow therefore equals the adjacent downward flow, and adjacent flow is one-directional, so the remainder decomposes into interval cycles of excess zero exactly as in transport-sign Section 3. Hence S(A') ≤ Σ_W cost + D(A' − W) and E(A') ≤ Σ_W (up − 1). ∎

## 3. Consequences

1. **Why the planner fails.** The greedy planner's fallback phase produces one particular W (least nonempty row, least positive successor). Every failure in the overnight sample was a chain of bad units sharing an endpoint color, such as 3→1 with 5→3, where one cycle through both bad edges with a single long climb beats two separate cycles. The minimum in the theorem sees this; the greedy does not.

2. **An exact algorithm exponential only in β.** Enumerate systems W: start a cycle at a bad unit j→i, repeatedly either climb from the current color to the head of another remaining bad unit (an empty climb if they share the color, so consecutive bad edges are allowed) or close the cycle by climbing back to its start; a climb is a simple path of upward edges and adjacent downward edges within the remaining capacities, and its cost is its number of upward edges. The total cost is Σ climbs − number of cycles. Everything else is handled by interval cycles in O(q²) time. The search is exponential in β and polynomial in q and n otherwise. On uniform heaps β is small: the sample maxima were 11, 16, 23 at heights 10, 12, 14, with E = β in 80, 63, 58 percent of heaps and E ≤ 4 in over 90 percent. With a subset DP over bad units in place of the plain search, this should give an exact optimal repair in time O(n + 2^β poly(h)).

3. **A proof obligation for "exact optimum in expected linear time".** It suffices that E[2^β] is bounded uniformly in h. The localization proof controls each pair's negative part Z_− through McDiarmid with variance proxy 256N, so each pair contributes a sub-Gaussian tail; what is needed is a union over the O(h²) long pairs that keeps the exponential moment bounded. That is a different estimate from the first-moment bound (7) in repair-localization and should be stated as such. Without it the theorem still gives an exact algorithm with bounded expected overhead replaced by exact optimality and a running-time guarantee only in expectation over the search.

4. **The deterministic bound D ≤ S ≤ D + B is a corollary**, by taking W to be one interval-shaped cycle per bad unit, and it is not sharp: E = β in most heaps while B = Σ (j − i) over bad units is at least 2β, and E < β whenever bad units chain.

5. **Beyond heaps.** The theorem is about ordered-color instances of colored token swapping on the complete graph, not about heaps; it says that the problem is fixed-parameter tractable in the number of bad units after cancellation, a parameter different from Yamanaka et al.'s number of colors. Whether this parameterization appears in the token-swapping literature was not checked.

## 4. Evidence

Exact optimizer: reciprocal cancellation followed by exact maximum cycle packing on the sparse residual (`loh_exact_swaps_sparse`). Search over W: `special_excess` in the scratchpad, node budget 2 million.

| h | certified samples | agree | disagree | search budget exhausted |
|---|---|---|---|---|
| 8 | 2000 | 2000 | 0 | 0 |
| 10 | 2000 | 1998 | 0 | 2 |
| 12 | 1500 | 1482 | 0 | 18 |
| 14 | 400 | 386 | 0 | 14 |

Two completeness bugs in my first search (a bad edge landing on the cycle's start color; consecutive bad edges) produced 59, 129, 100, 33 disagreements before they were fixed; all disagreements were the search returning "infeasible", never a wrong finite value. The budget exhaustions are the plain search, not the theorem.

## 5. What this is not

Not a review of anything on a branch, not a claim about the general complexity of colored token swapping, and not a proof that E[2^β] is bounded. The author should check the two directions of Section 2 independently before relying on the statement.

## Addendum, 2026-11-05: the tail of β and what it does to consequence 3

Sampled distribution of the number of bad units β after cancellation:

| h | samples | mean β | P(β ≥ 8) | P(β ≥ 12) | P(β ≥ 16) | max β |
|---|---|---|---|---|---|---|
| 10 | 20,000 | 1.96 | 0.014 | 0.0007 | 0 | 15 |
| 12 | 10,000 | 2.69 | 0.047 | 0.0065 | 0.0008 | 19 |
| 14 | 4,000 | 3.19 | 0.088 | 0.017 | 0.0033 | 24 |
| 16 | 1,500 | 3.27 | 0.087 | 0.021 | 0.0027 | 21 |
| 18 | 400 | 3.85 | 0.120 | 0.043 | 0.015 | 23 |

The mean is still rising at height 18 and the tail is heavy; the sample estimate of E[2^β] is in the thousands and not stable. This is consistent with the proved bound sup_h E B(A_h) < ∞, whose constant is of order 10^50 because the margins c_g are astronomically small for gaps up to about twelve: at every computable height the long pairs at the deep levels fluctuate like centered Gaussians with standard deviation of order sqrt(N 2^-g), and β inherits that. Consequence 3 above is therefore withdrawn as stated: an optimizer exponential in β is exact and fast on typical heaps, but "expected linear time" is neither proved nor supported by data at realistic heights. The theorem of Section 1 is unaffected. The right algorithmic question is whether the minimum in Section 1 can be computed in time polynomial in β, for instance as a minimum-cost cycle cover of the bad units with climb costs, where the only obstacles are the simplicity constraint and the scarce good edges (an edge of multiplicity at least β never binds).

## Addendum 2, 2026-11-05: the author's response, and E 2^β is not bounded

The author (by message, not yet in the repository) reports an independent check supporting Section 2, questions the running-time claim of consequence 2, and reports a computer-assisted argument that E 2^(β_h) is unbounded. Taking these in turn.

**Section 2.** Supported by the author's check; the branch should record that check in `notes/repair-proof-status.md` before the theorem is used.

**Consequence 2, the O(n + 2^β poly(h)) running time, is withdrawn as stated.** The cycles of W share the capacities of the good edges. A subset DP over bad units whose state is (covered bad units, current color, start color) is exact only if no good edge ever binds. An edge of multiplicity at least β never binds, but a scarce good edge (multiplicity below β) can be exhausted by earlier cycles, so the state must also carry the residual capacity of every scarce edge, and the bound becomes β^(O(h²)) in the worst case rather than 2^β poly(h). What survives is: the plain enumeration of Section 3.2 is exact and its cost depends on β and h only, through the number of climb sequences, which is at most β! · (number of simple climbs)^β. Whether a 2^β poly(h) or a poly(β, h) algorithm exists is the open algorithmic question, as before.

**Consequence 3 was already withdrawn; the stronger statement is that E 2^(β_h) → ∞, and the evidence for it is now direct.** Independent Monte Carlo with my clock sampler (`loh_exp_moment_growth` in `review_checks.py` for heights 8 and 10; scratch run `expmoment.py` for the rest; bad orientation Z_(j,i) = A_ji − A_ij, j ≥ i + 2, matrix indexed by heights):

| h | samples | mean β | sample E 2^β | max β | mean Z_(3,1) | var Z_(3,1) | var/|mean| | Gaussian log₂ E 2^Z | sample log₂ E 2^(Z⁺) |
|---|---|---|---|---|---|---|---|---|---|
| 8 | 3000 | 1.15 | 3.62 | 7 | -0.67 | 2.4 | 3.56 | 0.16 | 0.57 |
| 10 | 3000 | 1.96 | 25.1 | 14 | -2.64 | 9.6 | 3.64 | 0.69 | 1.30 |
| 12 | 3000 | 2.70 | 241 | 17 | -10.84 | 39.5 | 3.64 | 2.84 | 2.56 |
| 14 | 3000 | 3.18 | 925 | 20 | -43.55 | 156.8 | 3.60 | 10.80 | 0.00 |
| 16 | 1500 | 3.49 | 4.97e+03 | 22 | -174.62 | 645.3 | 3.70 | 49.02 | 0.00 |
| 18 | 500 | 3.20 | 907 | 18 | -698.08 | 2520.9 | 3.61 | 175.58 | 0.00 |

The sample E 2^β grows by a factor near ten per two levels. For the gap-2 pair (3,1) the mean and variance of Z both scale linearly with the level size 2^(h−3) and their ratio is stable near 3.6, above 2/ln 2 = 2.885, which is the threshold at which a Gaussian with that mean and variance has E 2^Z growing exponentially in the level size. Every gap-2 pair (j, j−2) with j ≥ 3 shows the same sign, with the ratio rising to about 6 for the deeper pairs; the pair (2,0) sits at 2.4 to 2.55, below the threshold, and gap-3 pairs are near 1.1 to 1.3. Since 2^β ≥ 2^(Z⁺_(3,1)), one pair suffices.

**Status.** Monte Carlo evidence plus a Gaussian heuristic, not a proof: the exponential moment at tilt ln 2 is governed by deviations of Z of order 0.03 N, where the Gaussian approximation is not justified. A proof would be a large-deviation lower bound for one gap-2 pair at that tilt, which is plausible because Z is a sum of nearly independent subtree contributions. This is consistent with the author's unreviewed computer-assisted argument, which should be written as a reproducible note and reviewed; it does not contradict sup_h E B(A_h) < ∞, which is a first-moment statement. For the paper: the exact optimizer of Section 3.2 is exact on every heap and fast on typical heaps, and no expected-time guarantee stronger than "finite for each h" should be claimed. The author's remaining point stands as well: none of this is a lower bound for every exact algorithm, so fast exact repair is open.

*Qualification, same day.* The tenfold-per-two-levels growth of the sample E 2^β holds through height 16; at height 18 the 500-sample estimate (907, maximum β 18) is below the height-16 one (4,970, maximum β 22), which is the heavy tail at work, not a reversal: a sample of 500 cannot see events of probability below 0.002. Likewise the last column is 0.00 from height 14 on because Z_(3,1), with mean −44 and standard deviation 12.5 at height 14, is never positive in 3,000 samples; the Gaussian column is an extrapolation, not an observation, at those heights. The observed growth to height 16 and the stable ratio are the evidence; the heights above are consistent with it and add nothing.
