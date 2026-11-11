# Repository consolidation: author self-review

| Field | Value |
|---|---|
| Reviewed commit | 901f02199510ce25be268b7402823e075847a6c4 |
| Base | c4a964b2acacfa5c6702731d8de7bd311b9502e7 |
| Imported repair source | 641d32cfa0207affeaa785ba05ad89308beb7c6d |
| Scope | Layout, imports, data paths, instructions, verification registry and CI |
| Method | Author self-review; pinned blob-verified snapshots, not a full local clone |
| Verdict | Computational migration checks pass; no new mathematical review or novelty claim |

## Verified

Before moving files, the documented inversion reproduction block and the existing
24-module X+Y runner passed. After migration:

- `python3 verify.py --track inversions`: 22 commands passed.
- `python3 verify.py --track repair`: 12 commands passed.
- `python3 verify.py --track xy`: 24 commands passed.
- `python3 verify.py --track review`: complete existing verify() assertions passed.
  Its additional default 100,000-trial reporting experiment is not part of these
  assertions and was not rerun.
- `python3 verify.py --track artifacts` and `--track protocol`: passed.

The existing review suite was preserved except its qualified import. All historical
review files, original inversion and repair JSON/JSONL data, and the inversion
manuscript .tex/PDF were byte-compared to their pinned sources and preserved.
Live Markdown links were checked and repaired; historical links retain their
original commit scope. The remaining apparent link in repair-limit is a math
expression, not a Markdown link.

## Findings and limits

1. There was no separate repair manuscript in any inventoried repair branch.
   The new index reports this and the registry will reject an unregistered future
   .tex source. A second paper build cannot be truthfully claimed yet.
2. The local TeX environment has no usable pdflatex format; format generation also
   fails in that environment. This is an environment failure, not a passing build.
   The clean GitHub Actions manuscript build must pass before merge.
3. The old workflows committed outputs directly to main. They now upload artifacts;
   verification is read-only and compatible with branch protection.
4. main was unprotected at inspection. The GitHub connector cannot administer
   protection, and the available browser is signed out of GitHub and ChatGPT.
   Required external settings are documented, not claimed applied.
5. Existing repair author proofs retain their pending-review status. This review
   does not reprove or independently audit any mathematical claim.
6. All old branches are retained. Repair-only files from the older branch match
   the imported ones except its superseded proof-status note. The prior-art branch
   changes are present in main, with newer constant-term material retained.
7. Optional LP/timing experiments and fine-precision reproduction are explicit in
   the manifest. Their absence from routine CI is not evidence they passed here.

## Remaining obligations

Obtain clean CI results on the final PR head. Apply external protection and Project
bootstrap settings. Retire old branches only after checking for newer concurrent
commits and confirming their durable replacement. New mathematical claims still
require their own scoped review.
