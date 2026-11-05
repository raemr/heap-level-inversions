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
| 9 | main | `36a035a` | 2026-11-05 01:23 | a8ce14b..36a035a | [2026-11-05-36a035a.md](2026-11-05-36a035a.md) | Adversarial self-review: known-scale unordered discovery and full sorting correct; original coordinate bound is relaxed; jointly unknown scale/order and novelty remain open. Remote review tag unavailable through the connector. |

Open items carried across passes are summarized in `CLAUDE.md` under
"Standing findings". Passes 4 and 5 concern the X+Y sumset track only; pass 6 concerns the
layer-ordered-heap swap-repair branch; pass 7 covers the xy restructuring and
the monotone-gap, lattice and quadratic-axis results; pass 8 reviews the proof
of s = delta and the downward-mover expansion on the proof-audit branch; the heap paper was unchanged after pass 3.
Pass 9 reviews the unordered X+Y discovery theorem. Its checker is
independently written, but its reviewer is the same assistant that authored
the theorem; it is not external review. See its header for the explicit
exception to the remote-tag convention.
