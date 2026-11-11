# Level-ordered heaps: research repository

Three investigations share a repository and history. Their claims and evidence
remain separate. Start with [the research map](RESEARCH.md).

| Track | Scope | Entry point |
|---|---|---|
| Inversions | Distribution of cross-level inversions in uniform random heaps | [Paper, notes and reproduction](inversions/README.md) |
| Repair | Heap-to-LOH swap costs and repair algorithms | [Status, algorithms and proof obligations](repair/README.md) |
| X+Y | Selection and full labelled pairwise-sum sorting | [Research index](xy/README.md) |

The inversion manuscript is in [inversions/paper/](inversions/paper/).
The repair track currently has research notes and algorithms; a separate compiled
repair manuscript was not present in the consolidated source branch.
No unrestricted quadratic X+Y sorting algorithm is established here.

## Reproduce

Python 3.10+, standard library for routine computational checks:

```sh
python3 verify.py
python3 verify.py --track inversions
python3 verify.py --track repair
python3 verify.py --track xy
python3 verify.py --track review
python3 verify.py --track artifacts
python3 verify.py --track papers
```

The default runs all routine computations, protocol checks and artifact validation.
Paper builds require TeX Live and Poppler and run separately. See
[verification.json](verification.json) for exact commands and optional experiments.
CI runs all routine jobs and existing paper builds on each PR.

## Contribute

Read [AGENTS.md](AGENTS.md). New research goes in track directories on short-lived
task branches, then into main through checked PRs. Findings on main may be open,
conditional, negative or unreviewed; their status must be explicit.

- [ChatGPT Project bootstrap](docs/chatgpt-project-instructions.md)
- [GitHub settings to enforce the workflow](docs/github-settings.md)
- [Migration record and old-path map](docs/repository-migration.md)
- [Reviews](reviews/README.md)

Research was prepared with AI assistance. Computational agreement, author proof,
independent implementation and external peer review are distinct evidence levels.
