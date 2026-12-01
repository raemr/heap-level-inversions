# Heap-to-LOH repair

This peer track contains the repair notes, exact computations and algorithms from
research/loh-repair-proof-audit at 641d32cfa0207affeaa785ba05ad89308beb7c6d.
Consolidation does not upgrade their review status.

Start with [the claim and proof-status table](notes/repair-proof-status.md).
The model permits arbitrary swaps without requiring intermediate heap validity.
The optimum S, downward bound D and fast planner cost R are different quantities.
The planner is not optimal on every heap. An expected-linear exact optimizer has
not been established. The exponential-moment and CLT proofs were checked in AI pass 16 (no gap found; same-model reviewer, not external human review).

| Question | Canonical note | Status |
|---|---|---|
| Exact swap characterization | [Arbitrary swaps](notes/arbitrary-swap-repair.md) | See proof-status and historical reviews |
| Transport sign and leading constant | [Transport sign](notes/transport-sign.md) | Previously reviewed proof |
| Mean correction | [Downward expansion](notes/downward-expansion.md) | Previously reviewed proof |
| Localized repair excess / planner | [Localization](notes/repair-localization.md) | Previously reviewed proof; general planner optimality false |
| Exponential moment | [Moment proof](notes/repair-exponential-moment.md) | Author proof; adversarially reviewed in AI pass 16 (no gap found; same-model reviewer, not external human review), [pass 16](../reviews/2026-11-11-pass-16-6a368c4.md) |
| Repair fluctuations | [CLT](notes/repair-clt.md) | Author proof; adversarially reviewed in AI pass 16 (no gap found; same-model reviewer, not external human review), [pass 16](../reviews/2026-11-11-pass-16-6a368c4.md) |

## Reproduce

From repository root:

```sh
python3 verify.py --track repair
python3 verify.py --track review
```

Exact commands and the optional NumPy/SciPy LP exploration are listed in
[verification.json](../verification.json). Existing JSON artifacts are preserved.
The exhaustive arbitrary-swaps generator writes to a temporary destination in CI.

## Manuscript

There is no separate repair .tex or .pdf in the imported branch. The repair
investigation is distinct from the distribution manuscript. When a repair paper
is consolidated here, place it under paper/ and register its build in the root
verification manifest; CI must then build both papers.
