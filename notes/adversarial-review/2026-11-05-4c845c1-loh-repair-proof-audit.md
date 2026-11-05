# Adversarial review pass 14: branch research/loh-repair-proof-audit at 4c845c1 (rebased)

| | |
|---|---|
| Reviewed commit | `4c845c155d2848e57a3a8c1bf00a27c9a993ec2e` |
| Branch | research/loh-repair-proof-audit, rebased onto main 19304e1 (the pre-rebase heads 253f682, 33b52b4, 6abc322 became 1862fc3, b8fcf45, 3f0067d) |
| Commit subject | Verify greedy repair exactly through height five and clarify open CLT obligations |
| Commit time | 2026-11-05 04:41 |
| Commits covered since pass 11 | the rebase (re-pinned below) and 4c845c1 |
| Review written | 2026-11-05 |
| How reviewed | Detached worktree at 4c845c1. Re-pin check: for each of the three reviewed heads, `git diff <tag> <replayed commit>` touches only paths main changed in the meantime (xy/, the review ledger, paper/, CLAUDE.md, README.md, review_checks.py, validate_artifacts.py, two notes added on main at b2b063a), so passes 8, 9 and 11 are re-pinned by dated lines in their files. New material: `repair_optimality.py` runs in 5 s and regenerates its result file identically; `linear_repair.py --verify` passes with the strengthened assertion. Its height-5 mean 1676168392714721931450732557/174392586840093308276990400 and its count of 33,838 matrices equal my class-based DP's values exactly, by a different state space (depth-by-target counts rather than ideal classes). |

**Verdict.** The commit does three things and all three are right: it incorporates the two prose clarifications from pass 9 (the equality step of the coarsening lemma now names A_canc and the coarse cancellation; the Chernoff step now conditions on the remaining sum), it fixes the vacuous optimality assertion in `linear_repair.py` (pass 9, finding 4), and it adds an exact height-5 computation that agrees with mine to the last digit. The rebase preserved every reviewed path. What the commit could not know is the overnight result that followed it: the planner is not optimal on heaps at heights 12 to 16 (addendum to pass 9), so the two status rows about R_h versus S_h are already out of date, and the new β data below show that the "bounded expected overhead" regime starts far beyond any computable height. Two merge hazards: the branch edits `CLAUDE.md` and its README section lacks main's TeX reproducibility paragraph.

---

## 1. Re-pins

Appended as dated lines to the pass files: pass 8 to 1862fc3, pass 9 to b8fcf45, pass 11 to 3f0067d. The tags stay on the original hashes, which remain in the repository's history.

## 2. Verified

- **Height-5 DP.** The transition weight (2 r_(d−1) − r_d)(2^(h−d+1) − 1)/(n − j) is the hook law; stopping at 2^h − 1 labels and filling the last column from the level sizes is correct because the final rank block is determined; reciprocal cancellation inside `cycle_count` is excess-preserving; the pruning bound mass/3 after cancellation is valid since no cycle of length two remains. Result matches my independent DP exactly (E_S, 33,838 matrices, E(R − S) = 0, gap distribution concentrated at 0).
- **Prose fixes.** Both match what pass 9 asked for and both are correct as written.
- **Status note.** The CLT paragraph states the threshold correction, the uniform remainder, the positivity obligation, and the in-probability transfer accurately. The "no common estimate for γ, τ, C_D" paragraph is right and matches my own retraction.

## 3. Findings

1. **Two status rows are superseded by data.** "E(R_h − S_h) converges, or tends to zero: open" and "R_h = S_h at every height or with probability 1 − o(1): open; the greedy planner is not optimal on arbitrary balanced matrices" should now read: the planner is not optimal on heaps; exact-optimum sampling shows R > S on 0.7, 1.3, 1.8 percent of heaps at heights 12, 14, 16 with a reproducible example (pass 9 addendum, `review_checks.loh_planner_gap_example`). The exact zeros through height 5 are a small-height phenomenon.

2. **The bounded-overhead regime is not visible at any computable height.** On sampled heaps the number of bad units β after cancellation has mean 1.96, 2.69, 3.19, 3.27, 3.85 at h = 10, 12, 14, 16, 18, and P(β ≥ 12) = 0.0007, 0.0065, 0.017, 0.021, 0.043. E B(A_h) likewise rises from 4.0 to about 7.3 over the same heights. All of this is consistent with the proved sup_h E B < ∞, whose bound is of order 10^50 because the margins c_g are tiny for gaps up to about twelve; it means the asymptotic statement says nothing about heaps of any size anyone will build. The repair paper should state the proved bound and, separately, the observed slow growth, and should not describe the overhead as "small" without a height.

3. **Reviewer proposal P1 is the route to exact optimality.** `notes/adversarial-review/2026-11-05-P1-exact-excess-characterization.md` characterizes E(A) as a minimum over cycle systems covering the bad units and gives an exact optimizer whose cost is exponential in β only. Given finding 2, that optimizer's running time has a heavy tail at realistic heights, and an expected-linear-time claim is not supported by the data; a polynomial-in-β method is the question to pursue. The author should check P1's two-direction proof independently before any of this enters the branch.

4. **Merge hazards.** (a) The branch modifies `CLAUDE.md` (31 lines in this commit, more in the replayed commits). Standing findings are the reviewer's record on main; the branch should carry its own status in `notes/repair-proof-status.md` and leave `CLAUDE.md` to main, or the merge will need manual resolution every time. (b) The branch's README section was written against 19304e1 and lacks the TeX reproducibility paragraph added on main at 4f19182; rebase again before merging. (c) `research/loh-repair` is still present; the note says deletion is pending a tool limitation. One command from the owner's shell removes it.

5. **Status note wording.** "Original review commit hashes remain the references for their historical checks; no blanket re-pin is claimed" is correct for the author to say; the re-pin is the reviewer's job and is done above.

## 4. Not verified

The DP's correctness at heights above 5 is not claimed by the script and not checked. The CLT obligations are stated, not proved; nothing in this commit attempts them.
