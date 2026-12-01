# Review index

[Historical review index](../notes/adversarial-review/README.md).
Existing review files retain their original paths, text and commit scope.
New reviews go here using [the template](../templates/review.md), with a row below.
Author self-reviews never count as external or independent proof review.

| Review | Scope | Type |
|---|---|---|
| [PRs #1–#8 adversarial audit](2026-11-30-pr-audit-639a88c.md) | Merged PRs at 639a88c plus PR #8 at ab7b491; one P1 and four P2 findings | Separate-session AI audit; not external human peer review |
| [Repository migration](migration-self-review.md) | Track layout, verification and provenance | Author self-review |
| [Pass 16: main 76067b6..6a368c4 and the imported repair proofs](2026-11-11-pass-16-6a368c4.md) | Repair exponential-moment theorem and CLT (proved, independently reviewed); manuscript prior-art paragraph; mean-constant conjecture; xy transfer notes; consolidation | Independent review (standing reviewer, a model instance; not external human review), tag `review/pass-16-6a368c4`. Erratum: the file's metadata names `6a368c4a`; the reviewed main commit is `6a368c4b707bab82136c4e1442d53e231d84f204` ([2026-11-30 audit](2026-11-30-pr-audit-639a88c.md)) |

Prior X+Y author self-reviews (imported from the original local investigation;
local source hashes are not upstream GitHub commits):

- [Subset Sum transfer](../notes/adversarial-review/2026-11-10-xy-138-self-review.md)
- [Four drop methods](../notes/adversarial-review/2026-11-10-xy-drop-methods-self-review.md)
