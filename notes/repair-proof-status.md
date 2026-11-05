# Repair proof audit: statements, dependencies, and reproduction

This branch starts at research/loh-repair commit e704ee0. It does not merge
into or modify main, the manuscript, or the independently evolving X+Y track.
The original repair work was covered by adversarial pass 6 on main. Pass 8,
pinned to 253f682, independently confirmed s=delta and checked the D_h
expansion except its unwritten uniform derivative estimate. The estimate is
now explicit in downward-expansion (2a)-(2c), pending fresh review.
Localization and the algorithm first appeared in the later commit 33b52b4;
pass 8 does not review them. Passing checks is not independent review.

For n=2^(h+1)-1, uniform distinct-label perfect binary heaps, arbitrary swaps,
and no intermediate heap constraint:

| Statement | Status and source |
|---|---|
| s=delta | Independently confirmed in pass 8; [transport-sign](transport-sign.md) now includes its requested probability justification |
| E D_h=delta n-eta h+C_D+o(1) | Working proof in [downward-expansion](downward-expansion.md); explicit derivative estimate fills the gap identified in pass 8, pending review |
| E(S_h-D_h)->tau<infinity | Proved via deterministic coarsening and stopped-profile concentration in [localization](repair-localization.md) |
| E S_h=delta n-eta h+C_S+o(1) | Consequence, with C_S=C_D+tau |
| O(n)-time repair with E(R_h-S_h)=O(1) | Algorithm, charging proof and defect bound in [localization](repair-localization.md), implemented in `linear_repair.py` |
| delta and eta numerical enclosures | Certified by integer/rational arithmetic and proved tails |
| C_D approximately -0.461344497786 | Uncertified Decimal evaluation of a proved convergent series |
| tau_2=1/32, tau_3=4633925/33554432 | Exact finite DST truncations; independently reproduced in the earlier reviewer addendum |
| C_S near 1.90 | Earlier Monte Carlo evidence only; no such decimal is certified by this branch |
| E(R_h-S_h) converges, or tends to zero | Open |
| Elementary/single-product evaluations, novelty | Not established |

The proof order is transport sign -> uniform margins -> localization.
The D_h expansion is independent of localization. Combining both gives C_S.
The deterministic algorithm uses localization only for its expectation bound.

## Reproduce the new claims

Python 3.10+, standard library only, from the repository root:

```sh
python3 transport_sign.py --verify
python3 downward_expansion.py --verify
python3 linear_repair.py --verify
python3 repair_localization.py --verify
```

Their stdout reproduces, respectively, `results/transport-sign.json`,
`results/downward-expansion.json`, `results/linear-repair.json`, and
`results/repair-localization.json`. No script writes files by default.
The original relevant certificates and identities are checked by
`repair_certificate.py --verify`, `closed_forms.py --verify`, and
`compact_mean.py --verify`.

## Specific review obligations

1. Check the newly explicit first-event bound in transport-sign Section 2.
   The coupling, finite certificates, large-gap argument and cut decomposition
   were already checked in pass 8.
2. Check the uniform coefficient and derivative bounds (2a)-(2c) in
   downward-expansion, including |eta_r-eta|<=3100*2^-r. The multiplier bound,
   boundary reindexing and remaining expansion argument were checked in pass 8.
3. Check balanced-addition monotonicity, the exact coarsening/lifting argument,
   and the one-address sensitivity lemma at a stopped prefix.
4. Check the finite-rank smoothing bound, the explicit small-N exception, and
   summability over gaps as well as depths. A Gaussian heuristic is not used.
5. Check the greedy algorithm's residual-cut charging proof. Matching the
   logarithmic term does not prove equality of the constant terms.

The localization bounds are intentionally very conservative. A useful
certified enclosure for C_S will require sharper quantitative work; no
empirical absence of rare events is used as a tail certificate.
