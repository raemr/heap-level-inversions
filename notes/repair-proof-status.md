# Repair proof audit: statements, dependencies, and reproduction

The repair line began at research/loh-repair commit e704ee0. The synchronized
LOH branches now incorporate main at d1508bb, including its xy/ restructuring,
without changing main or the manuscript. research/loh-repair is maintained as
a fast-forward alias of research/loh-repair-proof-audit; use the latter for
further repair development.

The original repair work was covered by pass 6. [Pass 8](adversarial-review/2026-11-04-253f682-loh-repair-proof-audit.md)
confirmed s=delta; [pass 9](adversarial-review/2026-11-05-33b52b4-loh-repair-proof-audit.md)
checked localization and the algorithm at 33b52b4; [pass 11](adversarial-review/2026-11-05-6abc322-loh-repair-proof-audit.md)
verified the missing derivative estimate at 6abc322. These are independent
project reviews, not journal peer review. The original reviewed commits remain
ancestors: synchronization uses a merge, not rewritten history. The two
localization prose clarifications supplied in pass 9 are incorporated here;
no new review pass or blanket re-pin is claimed.

For n=2^(h+1)-1, uniform distinct-label perfect binary heaps, arbitrary swaps,
and no intermediate heap constraint:

| Statement | Status and source |
|---|---|
| s=delta | Proved; independently checked in passes 8 and 11; [transport-sign](transport-sign.md) |
| E D_h=delta n-eta h+C_D+o(1) | Proved; missing estimate verified in pass 11; [downward-expansion](downward-expansion.md) |
| E(S_h-D_h)->tau<infinity | Proved; independently checked in pass 9; [localization](repair-localization.md) |
| E S_h=delta n-eta h+C_S+o(1) | Proved consequence, with C_S=C_D+tau; passes 9 and 11 |
| O(n)-time repair with E(R_h-S_h)=O(1) | Proved; algorithm and charging argument checked in pass 9; implemented in `linear_repair.py` |
| delta and eta numerical enclosures | Certified by integer/rational arithmetic and proved tails |
| C_D approximately -0.461344497786 | Uncertified Decimal evaluation of a proved convergent series |
| tau_2=1/32, tau_3=4633925/33554432 | Exact finite DST truncations; independently reproduced |
| E(S_h-D_h), h=1,2,3,4 | Exact: 0, 0, 2/429, 39597959/756197910; pass-9 ideal DP |
| C_S near 1.90, tau near 2.36 | Earlier Monte Carlo evidence only; no certified digits for either constant |
| E(R_h-S_h), h=1,2,3,4 | Exactly 0 in each case; pass-9 ideal DP with an exact optimizer |
| E(R_h-S_h) converges, or tends to zero | Open; finite exact zeros do not establish an asymptotic limit |
| R_h=S_h at every height, or with probability 1-o(1) | Open; the greedy planner is not optimal on arbitrary balanced matrices |
| Elementary/single-product evaluations, novelty | Not established |

The finite excesses at h=3 and h=4 are about 0.0047 and 0.0524.
They are finite-height quantities, whereas tau_k first takes h to infinity
with retained depth k fixed. In particular tau_3 is not E(S_3-D_3).
The localization theorem justifies the iterated limit, but its conservative
bounds give no useful numerical convergence rate at these small heights.
The exact finite data neither enclose nor certify the Monte Carlo candidates.

Since R_h>=S_h for every heap and the uniform finite model gives each heap
positive mass, the exact zero expectations imply optimality on every heap
through height 4. The branch's executable exhaustive word test asserts
optimality through height 3 (15 nodes); the independent ideal DP in
`review_checks.py` supplies height 4 (31 nodes).

The proof order is transport sign -> uniform margins -> localization.
The D_h expansion is independent of localization. Combining both gives C_S.
The deterministic algorithm uses localization only for its expectation bound.

## Reproduce

Python 3.10+, standard library only, from the repository root:

```sh
python3 transport_sign.py --verify
python3 downward_expansion.py --verify
python3 linear_repair.py --verify
python3 repair_localization.py --verify
python3 review_checks.py --verify
```

The first four stdout streams reproduce, respectively,
`results/transport-sign.json`, `results/downward-expansion.json`,
`results/linear-repair.json`, and `results/repair-localization.json`.
The fifth reruns the independent checks, including the exact height-4 data.
No command above writes files by default.

Earlier arguments and exact formulas:
[arbitrary-swap repair](arbitrary-swap-repair.md),
[maximum inversions](maximum-inversions.md),
[repair limit](repair-limit.md),
[solver-free certificate](repair-certificate.md),
[closed-form status](closed-form-status.md), and
[compact mean](compact-mean.md).
Their standard-library checks include `maximum_inversions.py --verify`,
`repair_certificate.py --verify`, `closed_forms.py --verify`, and
`compact_mean.py --verify`.

The historical numerical LP exploration `repair_limit.py --verify` requires
NumPy and SciPy. It is optional and is not in the standard-library reproduction
block or the manuscript's README reproduction block.

## Remaining mathematical questions

1. Certify numerical enclosures for C_D and tau (and hence C_S). The present
   localization bounds are effective but far too conservative for useful digits.
2. Resolve the exact optimality pattern beyond height 4, or find a heap
   counterexample; then investigate the limiting expected algorithm gap.
3. Establish novelty through a targeted literature and expert assessment.

The pass-9 wording corrections affect the coarsening/cancellation explanation
and conditioning on the remaining exponential sum. Their inequalities and
constants are unchanged. No empirical absence of rare events is used as a
tail certificate.
