# Repair proof audit: statements, dependencies, and reproduction

This branch starts at research/loh-repair commit e704ee0. It does not merge
into or modify main, the manuscript, or the independently evolving X+Y track.
The original repair work was covered by adversarial pass 6 on main. The proofs
and implementation listed here are subsequent work and have not been
independently reviewed. Passing their checks is not independent review.

For n=2^(h+1)-1, uniform distinct-label perfect binary heaps, arbitrary swaps,
and no intermediate heap constraint:

| Statement | Status and source |
|---|---|
| s=delta | Proved by analytic bounds plus exact interval certificates in [transport-sign](transport-sign.md) |
| E D_h=delta n-eta h+C_D+o(1) | Proved with a uniform summable remainder in [downward-expansion](downward-expansion.md) |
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

1. Check the uniform coupling thresholds, the large-gap event, and the finite
   interval checker as mathematical objects rather than trusting its asserts.
2. Check both regimes of multiplier bound (1) in downward-expansion, the
   boundary reindexing, and the dominated-convergence argument for C_D.
3. Check balanced-addition monotonicity, the exact coarsening/lifting argument,
   and the one-address sensitivity lemma at a stopped prefix.
4. Check the finite-rank smoothing bound, the explicit small-N exception, and
   summability over gaps as well as depths. A Gaussian heuristic is not used.
5. Check the greedy algorithm's residual-cut charging proof. Matching the
   logarithmic term does not prove equality of the constant terms.

The localization bounds are intentionally very conservative. A useful
certified enclosure for C_S will require sharper quantitative work; no
empirical absence of rare events is used as a tail certificate.
