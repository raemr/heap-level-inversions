# Track consolidation, November 10, 2026

This is a layout and workflow change, not a new mathematical review.

## Pinned sources

| Source | Commit | Disposition |
|---|---|---|
| main | c4a964b2acacfa5c6702731d8de7bd311b9502e7 | Base; preserves recent citations and constant-term work |
| research/loh-repair-proof-audit | 641d32cfa0207affeaa785ba05ad89308beb7c6d | Repair-only files imported; stale main/xy copies not substituted |
| research/loh-repair | 2bb449be8e67b4b360cdedaf337fa8964f6292d0 | Older repair files match imported files except superseded proof-status note; history retained |
| research/tree-inversion-prior-art-2026-11-10 | 9897dbf5d25ba5d5790aa72d77da1c7d3a13643e | Citation/source changes already present; main adds newer mean-constant discussion |

No existing branch is deleted in this change. The connector has no delete-ref
operation. Branch tips preserve historical variants. They can be retired after
this consolidation is merged and any concurrent work is checked. This does not
claim those branches are ancestors of main: the repair work was rebased earlier.

## Path map

| Former path | Current path |
|---|---|
| root heap scripts | inversions/<same filename> |
| paper/ | inversions/paper/ |
| root results/ | inversions/results/ |
| notes/ (except reviews) | inversions/notes/ |
| branch-only repair scripts, notes, results | repair/ with corresponding subdirectories |
| notes/adversarial-review/ | Unchanged historical archive |
| review_checks.py | Unchanged root location; shared cross-track checks |
| validate_artifacts.py | Root; now checks all three result directories |
| xy/ | Unchanged except instructions/live cross-track links |

The manuscript's historical `paper/build.sh` command remains a forwarding script.
Other old commands are translated using docs/migration-modules.json:
`python3 example.py` becomes `python3 -m inversions.example` or
`python3 -m repair.example`. Historical review reproduction commands retain their
original meaning at their pinned commits. Do not rewrite those reviews.

The inversion .tex and committed PDF are preserved byte-for-byte in the relocation.
No separate repair paper source/PDF exists in the inventoried branches. Its notes
and algorithms are consolidated, and the missing manuscript is explicitly listed
rather than fabricating a second build. The registry requires a build when that
manuscript is introduced. New repair CLT and moment proofs remain unreviewed.

## Verification and access

Main files were fetched at the pinned commit through authenticated GitHub access;
all downloaded blob hashes were checked. The shell lacks clone credentials, so
local validation uses that complete pinned snapshot. Remote commits are created
with actual upstream parents through the GitHub Git-data API, never by pushing
synthetic snapshot history. Repair-only files were similarly pinned and checked.

The pre-migration documented inversion checks and X+Y baseline passed. All
post-migration results and limitations are recorded in reviews/migration-self-review.md.
Existing JSON artifacts are retained; validation checks syntax and finite numbers,
not truth of their mathematical interpretation.

CI has separate protocol, inversion, repair, X+Y, cross-track review, artifact and
paper jobs. It no longer commits generated files directly to main. Expensive
optional runs are documented in verification.json rather than silently skipped.
The optional LP requires NumPy/SciPy. Ordinary checks use the standard library.

## External settings still required

Branch protection and ChatGPT Project instructions are not controlled by repository
files. See github-settings.md and chatgpt-project-instructions.md. The installed
GitHub connection lacks administration capability. main was unprotected when
inspected; do not describe it as protected until an administrator applies the rule.
