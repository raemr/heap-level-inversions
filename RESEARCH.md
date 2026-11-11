# Research map

| Track | Canonical index | Current boundary |
|---|---|---|
| Distribution | [inversions](inversions/README.md) | Probabilistic results; no algorithmic consequence inferred |
| Repair | [repair](repair/README.md) | Cost asymptotics and planner; general optimality is false; newer proofs await review |
| X+Y | [xy](xy/README.md) | Restricted algorithms and route-specific obstructions; unrestricted quadratic sorting unresolved |

## Adding or extending an investigation

Read root/track instructions, the index and relevant reviews. State a precise
question and baseline; update the canonical note for an existing question. For a
new question use templates/research-note.md and add a track-index row with status,
code/results and review/next obligation. Register new checks in verification.json.
Do not make branches the permanent home of research. Preserve negative results
with their actual scope. Main is the complete research record, not a claim that
every note is proved or independently reviewed.

Cross-track dependencies name a specific theorem or API and its assumptions.
Changing a dependency requires checks for every consumer. Root review_checks.py
currently covers all tracks; it is intentionally shared rather than duplicated.
There is no asserted implication from the inversion distribution to X+Y sorting.

## Current consolidation

See docs/repository-migration.md for pinned source commits, remaining branch
administration, and manuscript inventory. Historical reviews are immutable under
notes/adversarial-review/. Future work uses short-lived branches as in AGENTS.md.
