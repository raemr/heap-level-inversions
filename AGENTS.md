# Research repository protocol

This is the canonical workflow for all agents and contributors. Read RESEARCH.md,
the selected track's README.md and AGENTS.md, and relevant pinned reviews before
working. Track rules supplement these rules. Owner instructions in the current
session take precedence. Historical project memory and review summaries are in
docs/legacy-project-memory.md; it is context, not current workflow, so read the
pinned reviews before relying on their verdicts.

## Start each task

1. Refresh upstream, inspect status and open work, and identify the base commit.
   Preserve dirty files and concurrent changes. Never reset or force-push others' work.
2. Report: track, base commit, precise task/question, relevant prior review.
3. Use one short-lived branch: inversions/<task>, repair/<task>, xy/<task>, or
   infra/<task>. With an authenticated clone, use a separate worktree as needed.
   With connector-only access, pin the source tree and create commits with the
   actual upstream parent. A downloaded snapshot is not a clone or full history.
4. Search the track index before creating a note. Update the canonical note for
   an existing question; avoid continuation chains and duplicate investigations.

## Tracks and new research

- inversions/: distribution paper, its notes, scripts and results.
- repair/: repair statistics and algorithms, with its own manuscript status.
- xy/: labelled pairwise-sum ordering and selection investigations.
- reviews/: review entry point; historical reviews remain in
  notes/adversarial-review/ to preserve their paths and contents.
- tools/ and root verification files: infrastructure. Create shared/ only for
  code actually used by multiple tracks; record consumers and run their checks.

A new path begins with a precise question, model, baseline, useful outcome,
known counterexamples/reviews and reproducible check plan. Use
`templates/research-note.md` and add a row to the
track README. New tracks require a RESEARCH.md row, an index, instructions and
verification registration. A new direction does not require a permanent branch.

Keep substantive findings, failed transfers, counterexamples, limitations and
proof obligations in GitHub, with reproducing code/data when applicable. Scratch
without a defensible finding may remain temporary. A merged note records a result;
it does not certify it or promote it into a manuscript.

State evidence precisely: proved (with proof), certified (proved error bound and
interval computation), exact finite data, Monte Carlo evidence, conjecture,
conditional, refuted for a specified route, or unresolved. Keep correctness,
sharpness and novelty separate. Preserve labels for unreviewed author proofs.
Tests are not proofs; proof is not novelty; model instances are not external peers.

Every algorithm claim specifies input/output, ties, model, full construction,
query, reconstruction and output costs, space and error guarantee. State integer
bit/word costs and distinguish ordinary O, soft-O and O*. Do not turn a restricted
class or comparison bound into an unrestricted running-time result.

## Code, checks and artifacts

Python 3.10+, standard library for required checks. Use package imports and
`python3 -m <track>.<module>` from the root. New claim-bearing scripts implement
--verify, fail nonzero on assertion failure, and emit machine-readable results.
Register every script in verification.json as routine or explicitly optional with
its reason and reproduction command. Never silently drop a failing check.

Run `python3 verify.py --track <track>` and affected cross-track checks. Changes to
shared infrastructure require `python3 verify.py`. Paper edits also require
`python3 verify.py --track papers`; rebuild and commit the affected PDF. CI checks
all routine tracks on every PR. Expensive optional experiments are explicit and
must be run when a changed claim depends on them. Record seeds, parameters,
precision, commands and limitations. Do not overwrite evidence just to pass CI.

Keep mathematical edits separate from moves/import repairs. Update live links,
commands and artifact paths when moving files; retain a migration map for old
citations. Do not rewrite historical reviews or evidence to match new claims.

## Review and publication

Use templates/review.md. Pin the reviewed commit, scope, method, verdict and
remaining obligations. Distinguish author self-review, independently implemented
checks, independent proof review and external peer review. Keep prior reviews
immutable; corrections go in a new dated pass and are linked from the index.
Resolve or explicitly disclose relevant findings before manuscript promotion.
Do not infer novelty from successful tests or a bounded literature search.

Push coherent checkpoints to the task branch; use a draft PR for incomplete work.
Use prefixes inversions:, repair:, xy:, infra:. Merge through a PR after required
checks pass; never bypass protection or use bot commits directly to main. Preserve
milestones with tags. Delete a branch only after unique work is accounted for and
its durable replacement is verified; do not delete active concurrent work.

## End each task

Report findings/status, changed files, checks actually run (including failures),
review obligations, commit and PR links, and exactly what is local, pushed or
merged. Do not claim a GitHub save unless the remote write succeeded. If access
fails, provide a patch based on a named upstream commit and say it is unpushed.
