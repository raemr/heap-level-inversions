# Adversarial review pass 9: branch research/loh-repair-proof-audit at 33b52b4

| | |
|---|---|
| Reviewed commit | `33b52b41fe6e61b551a605eba6cd11a72f86e89b` |
| Branch | research/loh-repair-proof-audit (contains research/loh-repair; forked from main at 4ae4d71) |
| Commit subject | heap: prove excess localization and implement linear repair with bounded expected overhead |
| Commit time | 2026-11-04 22:19 |
| Commits covered since pass 8 | 33b52b4 only (253f682 was pass 8; the branch was extended, not rebased, so pass 8 stays pinned) |
| Review written | 2026-11-05 |
| How reviewed | Detached worktree at 33b52b4. Both new suites pass (`linear_repair.py --verify` 0.6 s, `repair_localization.py --verify` 0.2 s) and reproduce their result files. The files reviewed in pass 8 are byte-identical. Independent code in `review_checks.py` (`loh_localization_lemmas`, `loh_exact_finite`, `loh_stopped_profile_sensitivity`, `loh_uniform_error_bounds`, `loh_exact_swaps`, `loh_greedy_swaps`): a different exact optimizer (DFS over the explicit simple cycles of K_q), a reimplementation of the greedy planner from the prose, an exact ideal DP for heights 1 to 4, a brute-force check of the stopped-address sampler, and the finite-versus-limit error bounds against exact rank CDFs. |

**Verdict.** The theorem E(S_h - D_h) -> tau < infinity is proved. I checked every step of `notes/repair-localization.md`: the three deterministic lemmas of Section 1, the nested-ideal sampler and its truncation in Section 2, the finite-to-limit error accounting and the reverse-flow bound in Section 3, the McDiarmid step and the double summation in Section 4, the identification of tau through the digital-search-tree truncations in Section 5, and the charging proof for the greedy planner in Section 6. Every inequality I could test exactly holds, with large slack. Two sentences are wrong as written but the bounds they support are right (the Chernoff step in Section 3 and the compressed equality step in Section 1); both are repaired below. What changes a statement is the status table: `notes/repair-proof-status.md` lists the D_h expansion as "proved with a uniform summable remainder" although `notes/downward-expansion.md` is byte-identical to pass 8 and its Section 2 still asserts rather than proves |eta_r - eta| = O(2^-r). So E(S_h - D_h) -> tau is unconditional, while E S_h = delta n - eta h + C_S + o(1) is conditional on that paragraph; the table should say so. The deterministic linear-time planner is correct, matches my reimplementation swap for swap, and is better than the note claims: exact computation shows E(R_h - S_h) = 0 for every height through 4, so the row "E(R_h - S_h) converges, or tends to zero: open" now has exact finite data. The proof certifies no digits of tau; the bound sup E B(A_h) is astronomically large, as the note says, and the finite values are tiny (E(S_h - D_h) = 0, 0, 2/429, 39597959/756197910 for h = 1..4). Nothing here touches the heap paper.

---

## 1. Findings that change statements

1. **Status table overstates the D_h row.** `repair-proof-status.md` says E D_h = delta n - eta h + C_D + o(1) is "proved with a uniform summable remainder". The commit does not touch `downward-expansion.md`, whose Section 2 asserts uniform convergence of the scaled density and its derivatives and concludes |eta_r - eta| = O(2^-r) without an estimate (pass 8, finding 2). Consequences: the row "E S_h = delta n - eta h + C_S + o(1)" and the identity C_S = C_D + tau are conditional on that paragraph. The localization theorem itself (E(S_h - D_h) -> tau and the algorithm bound) needs only transport-sign and is unconditional. Split the table accordingly.

2. **Unfixed line in the dependency chain.** `transport-sign.md` Section 2 still derives "the first event has probability at least u/16" from 1 - exp(-z) >= z/2; that route gives slightly less than u/16 and the correct route is 1 - exp(-z) >= z exp(-z) (pass 8, finding 1). The constants c_g = L_g/2 that enter (3), (5) and (6) of the localization note inherit this. One line fixes it.

3. **The algorithm is exactly optimal at every height I can compute.** From the ideal DP (155 distinct boundary-profile histories at height 4) with an exact optimizer:

   | h | E S_h | E D_h | E(S_h - D_h) | E B(A_h) | E(R_h - S_h) |
   |---|---|---|---|---|---|
   | 1 | 0 | 0 | 0 | 0 | 0 |
   | 2 | 2/5 | 2/5 | 0 | 0 | 0 |
   | 3 | 659/429 | 219/143 | 2/429 | 4/429 | 0 |
   | 4 | 6248104069/1512395820 | 685434239/168043980 | 39597959/756197910 | 90613/865215 | 0 |

   Since R_h >= S_h pointwise, E(R_h - S_h) = 0 means the greedy planner is optimal on every heap of height at most 4, even though bad long pairs occur from height 3 on (E B > 0). It is also optimal on all 400 random heaps I repaired through n = 2047 (checked against the exact optimizer through n = 63). On general balanced matrices the greedy is not optimal: in 810 random 4- to 6-color matrices it lost one swap 17 times and two swaps once. So an exact statement about R_h = S_h, if one exists, must use the heap structure. The status row "E(R_h - S_h) converges, or tends to zero: open" should record the exact zeros, and the natural conjecture is R_h = S_h with probability 1 - o(1).

4. **`linear_repair.py` tests nothing about optimality.** Its exact branch asserts `optimum <= len(swaps)`, which R >= S makes true for every input. Assert equality on the 15-node words (it holds) or record the gap.

## 2. Section 1: the deterministic lemmas, verified

- **Monotonicity** S(A) <= S(A + T): correct. In an optimal unit decomposition of A + T, the |T| marked copies lie in at most |T| cycles; the untouched cycles are supported in A, so C_max(A) >= C_max(A + T) - |T| and the cost formula gives the claim. Subadditivity is immediate.
- **Defect bound (1)**: each good interval cycle has one upward edge, so E(T) = 0 and D(T) = B(A); A + T has no bad long pair, and the cut-balance argument of transport-sign (which I re-derived for an arbitrary finite balanced matrix with the sign pattern: after reciprocal cancellation, at every cut either nothing crosses or the adjacent downward edge carries exactly the long upward flow) gives S(A + T) = D(A + T). Hence E(A) <= B(A).
- **Coarsening (2), inequality direction** E(A^c) <= E(A): mapping a fine cycle to a coarse closed walk cannot increase upward edges, and a nontrivial walk splits into at least one cycle, so its coarse excess is at most the fine one.
- **Coarsening (2), equality case.** The sentence "Their coarse images are also two-cycles or loops, preserving coarse excess" compresses a step a referee will ask for. Written out: (i) cancellation preserves excess in the fine matrix, E(A) = E(A_canc), because an optimal decomposition can be made to contain every reciprocal two-cycle (two cycles using opposite edges are replaced by the two-cycle plus the spliced closed walk, which yields at least one cycle); (ii) the same statement in the coarse matrix shows an optimal decomposition of A^c contains all coarse two-cycles, in particular the images of the fine-cancelled pairs, so removing them gives E((A_canc)^c) <= E(A^c); (iii) the lift gives E(A_canc) <= E((A_canc)^c); together E(A) <= E(A^c) <= E(A). The lift itself is right: the matrix on colors 0..b with everything above collapsed to one color is balanced with the sign pattern, so it has an interval-cycle decomposition; its cycles through the collapsed color are exactly the return paths b -> b-1 -> ... -> i needed, with the correct multiplicity for each exit color j; and a lifted cycle stays simple. Note that at cut b the "adjacent" upward edge of the collapsed matrix contains fine long edges b -> j, j >= b+2, which can coexist with b+1 -> b after fine cancellation; the decomposition still works because those become two-cycles with empty descent.
- **General case of (2)**: E(A) <= E(A + T) + D(T) = E(A^c + T^c) + B_b(A) <= E(A^c) + B_b(A), using E(T^c) = 0 since coarse images of good interval cycles are good interval cycles, two-cycles or loops. Correct.
- **Numerics.** 150 random balanced matrices with 3 to 5 colors: (1), (2) and (8) hold; the equality case of (2) holds exactly in all 30 instances where no bad pair touches the collapsed colors; monotonicity and subadditivity hold under random balanced additions. The exact optimizer is a DFS over the explicit list of simple cycles of K_q, not the project's edge recursion.

## 3. Section 2: the sampler, verified

The parked-address process is the hook process: a frontier vertex is hit by a raw address with probability t_v/n, so conditional on success it has probability t_v/(n - j), which is the uniform-heap extension probability (for n = 7 I checked that every one of the 80 linear extensions gets mass 1/80). The nesting lemma is right, including the only nontrivial case (the extra vertex lies on the address path, where the smaller ideal fills it and the larger one fills the next vacancy). Brute force on the 7-node tree: for all 7^4 streams and k = 1..4, deleting an address changes the stopped ideal by at most one deletion and one addition (38,416 checks) and replacing one changes every level count by at most two (268,912 checks). The truncation at 4k raw draws needs success probability >= 1/2, which holds while at most n/2 vertices are occupied, as used.

## 4. Section 3: the finite-to-limit bounds, verified with one misstatement

- **Independence step.** The inter-occupation times are Exp(n - j) independent of which frontier vertex wins, so the occupation times are the order statistics of n i.i.d. Exp(1) and are independent of the labeling. Hence P(T_(h,r) <= -log(1 - k/n)) = P(R <= B) with B ~ Bin(n, k/n), 1-indexed rank. Correct.
- **Lipschitz step.** P(R = l) <= lambda_r/(n - l + 1) <= 4 lambda_r/n for l <= 3n/4; the Hoeffding tail for B > 3n/4 is exp(-n/8) since k <= n/2. Multiplying by N_r uses N_r lambda_r <= n. Correct.
- **Path comparison.** The density of T_(h,r) is at most its smallest rate lambda_r; the omitted tail has mean at most 2^-h; N_r lambda_r 2^-h < 2. The quantile shift is exactly log((n+1)/n). Correct. My total per boundary is 4 sqrt(k) + 3 + N_r exp(-n/8) <= 11 sqrt(N) + 3, so four boundaries give under 44 sqrt(N); the note's 64 sqrt(N) is safe.
- **Exact check.** For every height r and every block boundary k <= n/2 at heights h = 2..10 (438 cases), |N_r P(R <= k) - N_r P(T_r <= q_t)| is at most 5.8 percent of the bound 4 sqrt(k) + 3 + N_r exp(-n/8). Through h = 12 the worst ratio is the same (at h = r = t = 12, error 0.41 against bound 7).
- **Misstatement in (4).** "Condition on its first exponential" does not give 4 exp(-lambda_j t): conditioning on E_j and bounding the rest by the MGF gives (1 + lambda_j t M) exp(-lambda_j t). The correct one-liner conditions on the remaining sum: P(T_j > t) = E min(1, exp(-lambda_j (t - T_(j+1)))) <= exp(-lambda_j t) E exp(lambda_j T_(j+1)) = M exp(-lambda_j t) with M = prod (1 - lambda_j/lambda_(j+l))^-1 <= 1/prod(1 - 2^-l) = 3.4627 < 4. The bound (4) is right. Exact check: E A_ji <= N r_g for all long pairs at h <= 10, worst ratio 1.3 percent.

## 5. Sections 4 and 5: concentration, summation, identification

- McDiarmid with 4 k_max <= 8N addresses and sensitivity 8 gives exp(-t^2/(256 N)); the failure event has probability at most exp(-(N-1)/4) <= exp(-N/8) for N >= 2; Z and Z* lie in [-N 2^-g, N]. For N >= N_g = 65536/c_g^2 one has 64 sqrt(N) <= c_g N/4 and 2 exp(-N/8) <= c_g/4, so E Z* >= c_g N/2 and (5) follows. Correct.
- (6): splitting at T = max(N_g, 1024 c_g^-2 log(2/r_g)) gives at most 2 T r_g below and about 2 T r_g above (consecutive terms shrink by at least exp(-64)); the constant C absorbs the 1024 in front of the logarithm, which the displayed bracket omits. Summability over g follows since r_g c_g^-2 = exp(-2^(g-3) + O(g^2 + g log g)). The indexing d = h - i >= g, with pairs touching depth > k having d > k, is right.
- Section 5: the coarse matrix after retaining depths 0..k is a function of the first 2^(k+1) - 1 insertions, each frontier probability (2^(h-d+1) - 1)/(n - j) -> 2^-d, finitely many histories, so E E_(h,k) -> tau_k; tau_k is increasing because the k-truncation is the coarsening of the (k+1)-truncation; (2) and (7) squeeze E(S_h - D_h) between E E_(h,k) and E E_(h,k) + epsilon_k. Correct. The DST values tau_2 = 1/32 and tau_3 = 4633925/33554432 agree with my pass-6 computation.

## 6. Section 6: the algorithm

- Classification by repeated selection on the larger half is O(n) comparisons; queue construction and cycle execution are O(n); the planner is O(q^4) with q = h + 1. Executing a cycle of length l as l - 1 swaps against an anchor is correct (checked by the suite's level test and by my replay).
- Charging proof of (8): after cancellation the bad long edges are frozen; a surviving good long edge has an exhausted adjacent return edge on its span, so it is assigned to a cut whose adjacent downward edge is zero; at such a cut balance gives G_k + U_k = B_k; summing over cuts bounds all surviving upward mass by B(A); fallback cycles contribute (upward edges - 1) each. Correct. My reimplementation from the prose returns the same swap count as `linear_repair.repair` on 400 random heaps through n = 2047 and satisfies D <= R <= D + B everywhere.

## 7. Sharpness and framing

- **No digits.** At g = 6 the margin is c_6 = L_6/2 of order 10^-27, so c_6^-2 r_6 is of order 10^50; the proof's sup E B(A_h) is useless numerically, as the note says. The bottleneck is the uniform margin c_g for g up to about 12 (where 2^(g-3) finally dominates), not the tail machinery. A certified enclosure of tau needs sharper c_g, or a different route that avoids the double sum.
- **Slow convergence worth one sentence.** E(S_h - D_h) is 0.0047 at h = 3 and 0.052 at h = 4 while tau_3 = 0.138, tau_4 is claimed near 0.35 and the Monte Carlo tau is near 2.36. Readers will stumble on finite values far below the limit; the reason (the excess lives in the deep levels, whose transport entries only appear for large h, and the DST truncations describe the top of an infinite tree) should be stated next to the table of exact values. I also note E(S_h - D_h)/E B(A_h) is exactly 1/2 at h = 3 and 0.5001 at h = 4.
- **Paper-level statement.** With tau uncertified, the honest headline is E S_h = delta n - eta h + O(1), with C_S a Monte Carlo value, until either tau has a certified enclosure or the Section 2 estimate of downward-expansion is written. The new result that would carry a paper is the exact optimality pattern of finding 3 if it can be proved.
- **Housekeeping unchanged since pass 8.** `research/loh-repair` still exists, both branches still fork before the xy restructuring, and `repair_limit.py` still needs NumPy.

## 8. What could not be verified

The exact statistics stop at height 4 (height 5 needs ideals of size up to 31 in a 63-node tree, beyond my DP). The DST truncation tau_4 = 0.350763070272 claimed in the owner's earlier summary is still not reproduced; it is not asserted on this branch. The Monte Carlo value of tau is not re-measured.
