# Adversarial reviews, one file per reviewed commit

Each pass is pinned to the exact commit it examined, on whichever branch
that commit lives, and the commit is tagged `review/pass-<k>-<hash>` so it
survives rebases and branch deletion. All passes live on main: a branch is
mutable history and must not carry its own review. Files are named
`<date>-<hash>.md` for main and `<date>-<hash>-<branch>.md` otherwise. They
are never edited after the fact except to append a dated correction that
names the later pass which superseded a statement. When a reviewed branch is
rebased, the review still applies to the new head only if
`git diff review/pass-<k>-<hash> <new-head> -- <reviewed paths>` is empty;
record that check as a dated re-pin line in the pass file, otherwise the new
head needs a new pass. Independent checking code lives in
`review_checks.py` at the repository root; `python3 review_checks.py --verify`
reruns everything the passes relied on. The review standard is in `CLAUDE.md`.

| Pass | Branch | Reviewed commit | Commit time | Range covered | File | One-line verdict |
|---|---|---|---|---|---|---|
| 1 | main | `714f3ef` | 2026-11-04 13:35 | 714f3ef | [2026-11-04-714f3ef.md](2026-11-04-714f3ef.md) | Proof chain of the main theorem correct line by line. |
| 2 | main | `93a4571` | 2026-11-04 14:22 | 0d829e6..93a4571 | [2026-11-04-93a4571.md](2026-11-04-93a4571.md) | All three findings from the first pass were turned into theorems and verified: the kappa log n term (telescoping checked at N=24), signed positivity by Dirichlet uniqueness, the n^-1/9 rate. |
| 3 | main | `fd1451e` | 2026-11-04 14:52 | d9095f2..fd1451e | [2026-11-04-fd1451e.md](2026-11-04-fd1451e.md) | Floyd heapify uniformity (equal-fiber proof) verified; the earlier draft denied it and my first pass missed that, acknowledged here. |
| 4 | main | `56091af` | 2026-11-04 19:20 | 4ae4d71..56091af | [2026-11-04-56091af.md](2026-11-04-56091af.md) | New X+Y sumset track (research history, research map, five notes, five scripts). |
| 5 | main | `7517fae` | 2026-11-04 20:11 | b9a2b22..7517fae | [2026-11-04-7517fae.md](2026-11-04-7517fae.md) | Four more sumset commits (run certificates, adaptive oblique direction, arbitrary X plus one arithmetic progression in O(n^2), progression covers, stability). |
| 6 | research/loh-repair | `e704ee0` | 2026-11-04 19:18 | 4ae4d71..e704ee0 plus an uncommitted summary | [2026-11-04-e704ee0-loh-repair.md](2026-11-04-e704ee0-loh-repair.md) | Committed swap-repair mathematics correct; s = delta unproved with the right sufficient inequality; eta and C_D confirmed numerically to five digits but underived; excess convergence plausible, localization scale about 2,000 nodes per level, hard data stop at 63 nodes. |
| 7 | main | `9bd7199` | 2026-11-04 21:39 | 3debec5, b2b063a, 0f07eca, facf6d2, 9bd7199 | [2026-11-04-9bd7199.md](2026-11-04-9bd7199.md) | Two-track architecture implemented as specified; monotone-gap O(n^2 log(W+1)) and lattice-plus-drift O(n^2) theorems correct; the track keeps resolving its own hardness proxies; proofs in docstrings, model qualifier and citations owed. |
| 8 | research/loh-repair-proof-audit | `253f682` | 2026-11-04 22:11 | 74249cd, 253f682 | [2026-11-04-253f682-loh-repair-proof-audit.md](2026-11-04-253f682-loh-repair-proof-audit.md) | s = delta proved and independently confirmed; downward-mover expansion correct except an unwritten uniform-derivative estimate in its Section 2; C_D uncertified but matches independent extrapolation; excess convergence and algorithm still uncommitted. |
| 9 | research/loh-repair-proof-audit | `33b52b4` | 2026-11-04 22:19 | 33b52b4 | [2026-11-05-33b52b4-loh-repair-proof-audit.md](2026-11-05-33b52b4-loh-repair-proof-audit.md) | E(S_h - D_h) -> tau proved and verified step by step (two sentences repaired, no bound affected); status table overstates the D_h row, which is still conditional on the unwritten Section 2 estimate; greedy planner correct and exactly optimal through height 4 (E(R_h - S_h) = 0); tau has no certified digits. |
| 10 | main | `a8ce14b` | 2026-11-04 22:27 | bb52a28, a8ce14b | [2026-11-05-a8ce14b.md](2026-11-05-a8ce14b.md) | xy only: certificate discovery by capped Euclid correct and independently reimplemented; classical arithmetic, honest literature table; track standing unchanged. |
| 11 | research/loh-repair-proof-audit | `6abc322` | 2026-11-05 01:10 | 6abc322 | [2026-11-05-6abc322-loh-repair-proof-audit.md](2026-11-05-6abc322-loh-repair-proof-audit.md) | The Section 2 estimate requested in pass 8 is written and correct (|eta_r - eta| <= 3100 * 2^-r, true value about 0.11 * 2^-r), so the D_h and S_h expansions are proved; first-event line repaired; status table now accurate. |
| 12 | main | `36a035a` | 2026-11-05 01:23 | 36a035a, 355b1d0 | [2026-11-05-36a035a-independent.md](2026-11-05-36a035a-independent.md) | Independent review of the known-scale unordered theorem: correct, elementary, reproduced from scratch against brute force; the self-review S1 is accurate; supplied scale is the whole difficulty; discovery cost not tight. |
| S1 (self-review, not an independent pass) | main | `36a035a` | 2026-11-05 01:23 | a8ce14b..36a035a | [2026-11-05-36a035a.md](2026-11-05-36a035a.md) | Adversarial self-review: known-scale unordered discovery and full sorting correct; original coordinate bound is relaxed; jointly unknown scale/order and novelty remain open. Remote review tag unavailable through the connector. |
| 13 | main | `c1cc8e7` | 2026-11-05 04:55 | 19304e1, c1cc8e7 | [2026-11-05-c1cc8e7-submission.md](2026-11-05-c1cc8e7-submission.md) | Submission pass on the inversions manuscript: theorem statement matches the proofs, every number traced to its certificate, every reference verified, build clean, 21 of 21 commands pass; two process items (PDF reproducibility is toolchain-bound; the paper links a repository that is still private). Dated correction: the file was wrongly called public. Ready for a human read. |
| 14 | research/loh-repair-proof-audit (rebased) | `4c845c1` | 2026-11-05 04:41 | rebase onto 19304e1 (passes 8, 9, 11 re-pinned to 1862fc3, b8fcf45, 3f0067d), 4c845c1 | [2026-11-05-4c845c1-loh-repair-proof-audit.md](2026-11-05-4c845c1-loh-repair-proof-audit.md) | Pass 9 prose fixes and the optimality assertion done correctly; exact height-5 DP agrees with mine to the digit; status rows on R vs S superseded by the planner failures; bad-unit count still growing at height 18, so the proved O(1) regime is beyond computable heights; branch edits CLAUDE.md (merge hazard). |
| P1 (reviewer proposal, not a pass) | — | — | 2026-11-05 | — | [2026-11-05-P1-exact-excess-characterization.md](2026-11-05-P1-exact-excess-characterization.md) | Theorem: the repair excess S − D equals the minimum over simple-cycle systems covering the bad units of Σ(upward edges − 1); proof from the branch's two lemmas; 5,866 exact samples agree; implies an exact algorithm exponential only in the number of bad units and explains every planner failure. Awaits the author's check. |
| S2 (self-review, not an independent pass) | main | `0f55a6f` | 2026-11-05 | e2aa473..0f55a6f | [2026-11-05-0f55a6f-self.md](2026-11-05-0f55a6f-self.md) | Supplied rank-two sort and conditional triple-relation reduction correct; fast same-model oracle missing; no completed joint-discovery bound or novelty claim. |
| S3 (self-review, not an independent pass) | main | `eb76c8e` | 2026-11-05 | 4f19182..eb76c8e | [2026-11-05-eb76c8e-self.md](2026-11-05-eb76c8e-self.md) | Bounded projected-planar relations discharge the oracle and complete restricted quadratic joint discovery; integer bit costs charged; no general-input bridge, practical speedup, independent validation or novelty established. |
| S4 (self-review, not an independent pass) | main | `5963130` | 2026-11-05 | 2064bec..5963130 | [2026-11-05-5963130-self.md](2026-11-05-5963130-self.md) | Universal polynomial-coordinate realizations need Theta_p(n/log(n+1)) generators; fixed-rank bridge closed, integer existence not fast construction, local-DAG entropy certificate fails; no sorting lower bound or novelty claim. |
| S5 (self-review, not an independent pass) | main | `45b4696` | 2026-11-05 | 3c37005..45b4696 | [2026-11-05-45b4696-self.md](2026-11-05-45b4696-self.md) | Fully sorted small tiles retain superlinear abstract extension entropy, even with free coarse separation on a witness; exact counts checked; known fast local sorting is background, no numerical sorting lower bound or speedup. |
| S6 (self-review, not an independent pass) | main | `41d74eb` | 2026-11-05 | c6fcab3..41d74eb | [2026-11-05-41d74eb-self.md](2026-11-05-41d74eb-self.md) | Exact ranks from colored gap orders; vector decoding cubic; generic balanced-word aggregation recovers binary matrix products, but constructed words need not be realizable. No sorting speedup or novelty established. |
| 15 | main | `6d64d9f` | 2026-11-05 06:48 | c6fcab3..6d64d9f | [2026-11-05-6d64d9f.md](2026-11-05-6d64d9f.md) | xy gap-order ranks: every statement correct (identity, counts, product reduction, chunk bound); but Section 6 is Fredman 1976, constructing the word is sumset sorting at double size so the route is circular, an O(N log N) lookup decoder makes the cubic one a straw man, and only 8 of 16 permutation tables are realizable at n=2. Independent pass over self-review S6. |
| 16 | main | `6a368c4` | 2026-11-10 | 76067b6..6a368c4 (+ repair branch 96e0d37, 641d32c as imported) | [reviews/2026-11-11-pass-16-6a368c4.md](../../reviews/2026-11-11-pass-16-6a368c4.md) | Repair exponential-moment theorem and CLT verified (proved); manuscript prior-art paragraph accurate, PDF byte-reproducible; mean constant conjecture correctly labelled; xy transfer notes tautological; consolidation lossless. Later passes live in `reviews/`. |

Open items carried across passes are summarized in `CLAUDE.md` under
"Standing findings". Passes 4 and 5 concern the X+Y sumset track only; pass 6 concerns the
layer-ordered-heap swap-repair branch; pass 7 covers the xy restructuring and
the monotone-gap, lattice and quadratic-axis results; pass 8 reviews the proof
of s = delta and the downward-mover expansion on the proof-audit branch; pass 9
reviews the excess-localization proof and the linear repair algorithm on the same
branch; pass 10 covers the xy certificate-discovery commit on main; the heap paper
was unchanged after pass 3.
Row S1 is a self-review of 36a035a by the session that authored it; its checker is
independently written but it is not external review and carries no tag. Independent
pass numbers continue from 11: pass 11 covers the LOH follow-up commit that closes
the pass-8 gap; pass 12 is the independent review of 36a035a; pass 13 is the submission pass on
the inversions manuscript at c1cc8e7.
