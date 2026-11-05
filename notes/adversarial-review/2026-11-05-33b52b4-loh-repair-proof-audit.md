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

## Addendum, 2026-11-05: overnight evidence run (corrects finding 3)

Independent code: `loh_exact_finite_classes`, `loh_sample_matrix`,
`loh_exact_swaps_sparse`, `loh_planner_gap_example` in `review_checks.py`.
Nothing on the branch changed; this addendum adds data, not a re-review.

**Correction to finding 3.** The planner is not optimal in general, and the
conjecture I suggested there ("R_h = S_h with probability 1 - o(1)") is
contradicted by data. With an exact optimizer on sampled heaps (reciprocal
cancellation, which preserves the optimum, then exact maximum cycle packing on
the sparse residual; every sample certified):

| h | n | samples | exact E(S_h - D_h) | s.e. | E B(A_h) | samples with R > S | total gap |
|---|---|---|---|---|---|---|---|
| 12 | 8,191 | 3,000 | 2.204 | 0.040 | 5.73 | 21 (0.7%) | 21 |
| 14 | 32,767 | 1,500 | 2.256 | 0.060 | 6.32 | 20 (1.3%) | 24 |
| 16 | 131,071 | 600 | 2.513 | 0.104 | 7.29 | 11 (1.8%) | 11 |

The failure rate grows with h. A reproducible example (`loh_planner_gap_example`,
seed 9012, sample 134 at h = 12) has S = 1429, R = 1430, D = 1425, B = 10; its
residual after cancellation has bad long edges 5 -> 3 (3 units), 7 -> 5 and
11 -> 9. So the status row "E(R_h - S_h) converges, or tends to zero" stays
open with the sign of the evidence reversed: E(R_h - S_h) is about 0.007,
0.016, 0.018 at h = 12, 14, 16, small but not visibly decreasing. The exact
zeros through height 5 (below) are a small-height phenomenon. The theorem's
bounded-overhead statement is unaffected. The Monte Carlo values in the first
sentence of my earlier Section 1 item 3 ("optimal on all 400 random heaps
through n = 2047") were at heights where the failure rate is below 0.5 percent
and are consistent with this table.

**Exact height 5.** The class-based ideal DP (canonical nested pairs, two
phases, agreeing with the plain DP at heights 1 to 4 fraction for fraction and
summing to the exact normalizer) gives, over 33,838 boundary histories, the same
count the branch reports:

    E(S_5 - D_5) = 1202782762096574327399397479/6452525713083452406248644800 = 0.186404954...
    E B(A_5)     = 516163693816214039315735647/1382684081375025515624709600  = 0.373305587...
    E(R_5 - S_5) = 0 exactly.

**tau_4.** The branch's `repair_localization.py --depth 4` returns the rational
6947578383871838638185640475/19807040628566084398385987584 = 0.35076307027168...,
which rounds to the claimed 0.350763070272. This is the branch's own code (88,057
terminal states, about one minute). My own DST implementation, which reproduced
tau_2 and tau_3, was killed by the kernel at 14 GB on tau_4, so the value is
reproduced but not yet independently.

**tau by Monte Carlo, with the planner bias separated.** Planner values
E(R_h - D_h) at h = 10, 12, 14, 16, 18: 1.730, 2.130, 2.283, 2.319, 2.464 with
standard errors 0.012, 0.024, 0.041, 0.044, 0.076 (the two h = 16 and h = 18
batches pooled by weight). Exact values are in the table above. Both are
finite-height expectations; the standard errors measure sampling error around
those, not distance from tau. They are consistent with the owner's Monte Carlo
tau near 2.36 and establish nothing beyond corroboration. Convergence in h is
slow: the exact value moves from 0.186 at h = 5 to about 2.2 at h = 12.

**Prior art the repair paper must cite.** Model, what was inspected, and what
remains heap-specific.

| Source | Inspected | Established there | Heap-specific remainder |
|---|---|---|---|
| Yamanaka, Horiyama, Keil, Kirkpatrick, Otachi, Saitoh, Uehara, Uno, *Swapping colored tokens on graphs*, WADS 2015; Theoret. Comput. Sci. 729 (2018) 1–10, doi 10.1016/j.tcs.2018.03.016; arXiv:1803.06816 | abstract and statement | c-Colored Token Swapping on complete graphs is fixed-parameter tractable in the number of colors c; NP-complete for unbounded c | Arbitrary-swap layer repair is exactly this problem with c = h + 1 colors, so an exact optimizer with running time f(h)·poly(n) exists in principle. The paper must say so before presenting its planner; the planner's claim is O(n) with bounded expected overhead, not exact optimality. |
| Bonnet, Miltzow, Rzążewski, *Complexity of token swapping and its variants*, STACS 2017; Algorithmica 80 (2018) 2656–2682; arXiv:1607.07676 | abstract and the colored-token section as summarized | colored token swapping on cliques NP-hard with Omega(n) colors; W[1]-hardness of plain token swapping in the number of swaps | hardness source for the general problem; irrelevant to the random-input expectation |
| Cayley's formula and the cycle formulation S = M - C_max | classical | minimum transpositions equals size minus number of cycles for permutations; for colored tokens on the complete graph, mass minus the maximum cycle decomposition | the branch's `arbitrary-swap-repair` note already proves the formulation; cite the token-swapping literature for it |
| Kreitzberg, Pennington, Lucke, Serang, *Fast exact computation of the k most abundant isotope peaks with layer-ordered heaps*, Anal. Chem. 92 (2020) 10613–10619; arXiv:2004.07444 | abstract | introduces the layer-ordered heap | motivation only |
| Pennington, Kreitzberg, Lucke, Serang, *Optimal construction of a layer-ordered heap*, arXiv:2007.13356 (2020) | abstract | LOH construction cost | the repair problem starts from a heap, not from unsorted input; cite as the construction baseline |
| Serang, PeerJ Comput. Sci. 7 (2021) e501; Kreitzberg, Lucke, Pennington, Serang, PeerJ Comput. Sci. 7 (2021) e483 | abstracts | LOH-based optimal selection on X+Y and on m-fold sums | motivation; no asymptotics of random heaps |
| Kaplan, Kozma, Zamir, Zwick, *Selection from heaps, row-sorted matrices and X+Y using soft heaps*, SOSA 2019, OASIcs 69, 5:1–5:21; Frederickson and Johnson, J. Comput. System Sci. 24 (1982) 197–208 | abstracts | the competing selection algorithms | context for why LOHs exist |
| Doberkat, Inform. and Control 61 (1984) 114–131; Schaffer and Sedgewick, J. Algorithms 15 (1993) 76–100; Bollobás, Fenner, Frieze, J. Algorithms 20 (1996) 205–217; Frieze, Inform. Process. Lett. 27 (1988) 103–109; Hwang and Steyaert, in Mathematics and Computer Science II (Birkhäuser 2002) 294–310 | bibliographic records and abstracts | analyses of random heaps: Floyd construction, heapsort on a uniform heap, best case, counting | none of these studies the rank-by-level law or any distance to layer order; the exact rank-tail formula and the transport matrix appear to be new in this setting, which is a statement about what was inspected, not a priority claim |
| Panholzer and Prodinger, level of nodes in heap-ordered trees (several papers) | abstracts | depth of the node with label j in random heap-ordered (increasing plane) trees | different model: increasing trees, not the perfect binary heap; cite to pre-empt the confusion |
| Knuth, TAOCP vol. 3, Section 6.3; Flajolet and Sedgewick, SIAM J. Comput. 15 (1986); Drmota and Szpankowski, J. Combin. Theory Ser. A 118 (2011) on the DST profile | standard references | digital search tree depth and profile asymptotics | context for the tau_k truncations, which are DST functionals |

Not inspected: the proofs in Yamanaka et al. and Bonnet et al.; the full
text of Hwang and Steyaert and of Frieze 1988.

## Re-pin, 2026-11-05

The branch was rebased onto main 19304e1; this pass's commit 33b52b4 was replayed as b8fcf45. `git diff review/pass-9-33b52b4 b8fcf45` touches only paths changed on main in the meantime (xy/, the review ledger, paper/, CLAUDE.md, README.md, review_checks.py, validate_artifacts.py, and two notes added on main at b2b063a); every path reviewed here is byte-identical. Pass 14 records the check. The tag stays on 33b52b4.
