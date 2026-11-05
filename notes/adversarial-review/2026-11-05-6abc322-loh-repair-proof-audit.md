# Adversarial review pass 11: branch research/loh-repair-proof-audit at 6abc322

| | |
|---|---|
| Reviewed commit | `6abc322d3979402fa49e8c93261adbfdc9befe38` |
| Branch | research/loh-repair-proof-audit (contains research/loh-repair; forked from main at 4ae4d71) |
| Commit subject | heap: close pass-8 derivative estimate gap and document first-event bound |
| Commit time | 2026-11-05 01:10 |
| Commits covered since pass 9 | 6abc322 only (33b52b4 was pass 9; extended, not rebased) |
| Review written | 2026-11-05 |
| How reviewed | Detached worktree at 6abc322. `downward_expansion.py --verify` passes in 4 s and regenerates its result file identically; `transport_sign.py` is unchanged. Independent code in `review_checks.py` (`loh_eta_tail_estimate`): the majorants M_1, M_2, M_3 summed exactly, the coefficient bounds (2a) sampled on the x interval, and |eta_r - eta| computed directly from the hypoexponential series with rates 2^l - x/2 for r = 1..24 against the claimed 3100 * 2^-r. |

**Verdict.** This commit answers pass 8 findings 1 and 2 and pass 9 finding 1. The estimate that was missing from Section 2 of `notes/downward-expansion.md` is now written as (2a)-(2c) and it is correct: I re-derived the coefficient formula b_l(x), both bounds in (2a), the five rectangle bounds (2b) termwise, the two-step Lipschitz argument for the t-derivative, and the final constant, which my sharper bookkeeping puts at 1669 against the note's 3049 < 3100. With this, E D_h = delta n - eta h + C_D + o(1) is proved, and so (with pass 9) is E S_h = delta n - eta h + C_S + o(1) with C_S = C_D + tau. The first-event line in `notes/transport-sign.md` now uses 1 - e^-z >= z e^-z and is correct; the explicit rate s - s_K <= 2^-(K+1) is recorded. The status table in `notes/repair-proof-status.md` is now accurate about what was and was not reviewed. Numerically the new estimate is loose by a factor of about 25,000 (the true |eta_r - eta| is about 0.11 * 2^-r), which costs nothing here but matters if C_D is ever to be certified through this route. No open proof obligation remains on this branch except the ones listed in pass 9 Section 7 (no digits for tau; the exact-optimality pattern of the planner).

---

## 1. Section 2 of downward-expansion, verified line by line

- **Coefficients.** From b_l = prod_(k != l) a_k/(a_k - a_l) with a_k = 2^k - x/2, splitting k < l and k > l gives b_l(x) = (-1)^l 2^-l(l+1)/2 prod_(k != l)(1 - x 2^-k-1)/(Q_l Q_infinity), which is the displayed formula with q = 1/2. Each product factor is at most 1 and Q_l >= Q_infinity = 0.28879 > 9/32, so |b_l| <= (32/9)^2 w_l = 12.64 w_l < 17 w_l. The logarithmic derivative is -sum 2^-k-1/(1 - x 2^-k-1), bounded in absolute value by 1/(1 - x/2) <= 4/3 for x <= 1/2, so |b_l'| <= 16.9 w_l < 23 w_l. Sampled check at eleven x values and l <= 11: the worst ratios to the stated bounds are 0.70 and 0.52.
- **Majorants.** M_1 = 2.6416, M_2 = 6.2833, M_3 = 26.133 by exact summation; the note's 3, 7, 27 hold.
- **(2b).** Each bound is termwise with e^-a_l t <= 1, a_l <= 2^l and t <= 3: the x-derivative needs 23 a_l + 17/2 + (17 t/2) a_l <= 57 * 2^l and the mixed derivative 23 a_l^2 + 17 a_l + (17 t/2) a_l^2 <= 66 * 4^l; both arithmetic claims are right (57 = 23 + 8.5 + 25.5; 65.5 <= 66). Uniform convergence of the differentiated series on the rectangle justifies termwise differentiation, including the right derivative at x = 0.
- **(2c).** t(x) = -2 log(1-x)/x = 2 + x + 2x^2/3 + ... lies in [2, 2 + x/(1-x)] subset [2, 3]. The two-step comparison gives |d_t f_x(t(x)) - d_t f_0(2)| <= (66 M_2 + 34 M_3) x. The note then bounds 1/(1-x) by 2 on every term and gets (166 M_2 + 68 M_3 + 17 M_1) x < 3049 x. Writing 1/(1-x) = 1 + x/(1-x) and bounding only the two explicit remainder terms gives (100 M_2 + 34 M_3 + 17 M_1) x < 1669 x; either way the claim |eta_r - eta| <= 3100 * 2^-r is proved.
- **Direct check.** From the series with 60 rates, |eta_r - eta| / 2^-r is 0.1286, 0.1164, 0.1120, ... decreasing to 0.1082 at r = 24, so the estimate is correct and loose by about 2.5 * 10^4. The eta value recomputed this way agrees with the certified one to 19 digits, the truncation level.

## 2. transport-sign, the repaired line

Rate r = 1 - x/2 in [1/2, 1]; P(5u/4 <= E <= 3u/2) = e^-5ru/4 (1 - e^-ru/4) >= (ru/4) e^-3ru/2 >= (u/8) e^-3u/2 >= u/16 because e^-3u/2 >= 1 - 3u/2 >= 125/128 for u <= 1/64. Correct. The remaining events still use 1 - e^-z >= z/2 for z <= 1, which is valid there. The explicit rate 0 <= s - s_K <= 2^-(K+1) follows from the omitted downward mass sum_(i > K) p_i.

## 3. Status table and prose

`repair-proof-status.md` now distinguishes what pass 8 checked, what 6abc322 added, and that localization and the algorithm were not covered by pass 8. That is accurate; pass 9 covers them. Two rows still deserve edits after pass 9: "E(R_h - S_h) converges, or tends to zero: open" should record the exact zeros through height 4, and "C_S near 1.90: Monte Carlo evidence only" is right but should sit next to the exact finite values of E(S_h - D_h) so that a reader is not surprised by 0.052 at height 4.

## 4. What this pass does not do

It does not recheck the parts of these two notes verified in passes 8 and 9; the only changed hunks are the ones listed above, confirmed by the diff. It does not certify C_D: the new tail bound 3100 * 2^-R and the existing B-series tail bound do not cover rounding or truncation in the evaluation of (3), as the note itself says.

## Re-pin, 2026-11-05

The branch was rebased onto main 19304e1; this pass's commit 6abc322 was replayed as 3f0067d. `git diff review/pass-11-6abc322 3f0067d` touches only paths changed on main in the meantime (xy/, the review ledger, paper/, CLAUDE.md, README.md, review_checks.py, validate_artifacts.py, and two notes added on main at b2b063a); every path reviewed here is byte-identical. Pass 14 records the check. The tag stays on 6abc322.
