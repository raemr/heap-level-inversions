# Repair proof audit: statements, dependencies, and reproduction

Consolidation note (2026-11-10): this record now lives in the repair/ track.
The branch narrative below describes the pinned source before consolidation;
see [the migration record](../../docs/repository-migration.md) for current layout.
No claim or review status is upgraded by the move.

The repair line began at research/loh-repair commit e704ee0. The active
research/loh-repair-proof-audit branch was rebased onto main at 19304e1,
with the original repair commits replayed in order. It is not yet based on
current main; this update touches only repair work. Original review commit hashes
remain the references for their historical checks; no blanket re-pin is
claimed. The old research/loh-repair ref is pending deletion because the
connector exposes no delete-ref operation and the browser is not signed in.

The original repair work was covered by pass 6. [Pass 8](../../notes/adversarial-review/2026-11-04-253f682-loh-repair-proof-audit.md)
confirmed s=delta; [pass 9](../../notes/adversarial-review/2026-11-05-33b52b4-loh-repair-proof-audit.md)
checked localization and the algorithm at 33b52b4; [pass 11](../../notes/adversarial-review/2026-11-05-6abc322-loh-repair-proof-audit.md)
verified the missing derivative estimate at 6abc322. These project reviews used separate implementations and arguments, but author
and reviewer are instances of the same model and can share blind spots.
They are not external peer review. The two localization prose clarifications supplied in pass 9 are incorporated
here. Historical reviews retain their original scope; rebased changes and
new finite checks await the next review.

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
| E(R_5-S_5) | Exactly 0 over all 33,838 reachable transport matrices; `repair_optimality.py`; independently corroborated in pass 14 on main |
| E(R_h-S_h) converges, or tends to zero | Open; finite exact zeros do not establish an asymptotic limit |
| R_h=S_h at every height | False: reproducible heap counterexample reported in `review_checks.loh_planner_gap_example` on main; P1 addenda |
| P(R_h=S_h)->1 | Not established; the earlier suggested conjecture was retracted. Sample failure rates 0.7%, 1.3%, 1.8% at h=12,14,16 are Monte Carlo, not limiting probabilities |
| P1 exact excess characterization | Section 2 checked below against the two existing deterministic lemmas; author self-check, not a new independent pass |
| O(n+2^beta poly(h)) exact-repair runtime | Withdrawn: shared good-edge capacities require additional state; no such runtime is proved |
| sup_h E[2^beta_h]<infinity | False by the [computer-assisted exponential-moment proof](repair-exponential-moment.md); author proof and arithmetic certificates, no gap found in AI pass 16 |
| CLT for D_h,S_h,R_h with common strictly positive variance | Author proof in [repair CLT](repair-clt.md), no gap found in AI pass 16 |
| Var(D_h)/n, Var(S_h)/n, Var(R_h)/n converge to sigma_D^2 | New L2 proof and uniform second-moment defect bound in [repair CLT](repair-clt.md); not inferred from the CLT alone |
| Numerical value of sigma_D^2 | Not certified or numerically claimed; constructive block formula and error bounds in repair-clt Section 5 |
| Elementary/single-product evaluations, novelty | Not established |

The finite excesses at h=3 and h=4 are about 0.0047 and 0.0524.
They are finite-height quantities, whereas tau_k first takes h to infinity
with retained depth k fixed. In particular tau_3 is not E(S_3-D_3).
The localization theorem justifies the iterated limit, but its conservative
bounds give no useful numerical convergence rate at these small heights.
The exact finite data neither enclose nor certify the Monte Carlo candidates.

Since R_h>=S_h for every heap and the uniform finite model gives each heap
positive mass, the exact zero expectations imply optimality on every heap
through height 4. The new transport-matrix DP extends this exact finite
conclusion to height 5 (63 nodes). The branch's exhaustive word test asserts
optimality through height 3 (15 nodes); the independent ideal DP in
`review_checks.py` supplies height 4 (31 nodes).

The proof order is transport sign -> uniform margins -> localization.
The D_h expansion is independent of localization. Combining both gives C_S.
The deterministic algorithm uses localization only for its expectation bound.

## Reproduce

Python 3.10+, standard library only, from the repository root:

```sh
python3 -m repair.transport_sign --verify
python3 -m repair.downward_expansion --verify
python3 -m repair.linear_repair --verify
python3 -m repair.repair_localization --verify
python3 review_checks.py --verify
python3 -m repair.repair_optimality --verify
python3 -m repair.repair_exponential_moment --verify
python3 -m repair.repair_exponential_moment --verify --fine
python3 -m repair.repair_clt --verify
```

The first four stdout streams reproduce, respectively,
`results/transport-sign.json`, `results/downward-expansion.json`,
`results/linear-repair.json`, and `results/repair-localization.json`.
The fifth reruns the independent checks, including the exact height-4 data.
The sixth reproduces `results/repair-optimality.json` through height 5.
The next two reproduce the standard and fine exponential-moment certificates.
The final command reproduces `results/repair-clt.json` (exact finite diagnostics).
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

Priority: adversarial review of the new exponential-moment and repair-CLT
proofs; no new numbered self-review is being added.

1. Certify numerical enclosures for C_D and tau (and hence C_S). The present
   localization bounds are effective but far too conservative for useful digits.
2. Investigate the limiting expected greedy gap and exact optimization with
   shared capacities; counterexamples to universal greedy optimality are known.
3. Establish novelty through a targeted literature and expert assessment.

The pass-9 wording corrections affect the coarsening/cancellation explanation
and conditioning on the remaining exponential sum. Their inequalities and
constants are unchanged. No empirical absence of rare events is used as a
tail certificate.

## Repair fluctuation theorem: author proof, reviewed in AI pass 16

[repair-clt.md](repair-clt.md) now supplies the previously missing steps.
The stopped-address sampler gives
Var(D_h-D_h^K)<=24*2^(h-K), where D_h^K retains heights 1,...,K above the
leaves. It controls the centered tail uniformly, so no simultaneous
Bahadur expansion over an increasing number of levels is required.

For fixed K the note proves the random-threshold correction in L2:
each raw level count is corrected by a_r times the global empirical count,
a_r=p_r f_r(q_r)/exp(-q_r). A local-increment covariance bound and binomial
order-statistic tails control the remainder. An independent-clock block
projection supplies the fixed-time CLT and variance limit.

Strict positivity is proved after correction: conditional on all nonleaf
clocks, the leaf score is a positive sum of nested threshold indicators.
Its conditional variance has a uniform positive lower bound. The tail
estimate then transfers both the CLT and variance limit to D_h.

The existing defect estimates also imply sup_h E B_h^2<infinity (new
Minkowski/dyadic summation in repair-clt Section 6). Consequently S_h-D_h
and R_h-D_h are uniformly L2-bounded. This supplies both CLT and variance
transfer, rather than inferring variance convergence from a first-moment
bound. All three variables have the same positive limiting variance and
may be centered at delta*n. No certified digits of that variance are claimed.

These are author proofs with finite diagnostics, not a new independent pass.
The previous open obligations are addressed by the note, pending adversarial
review of the arguments; historical reviews are not retroactively extended.

There is still no claimed common estimate for gamma, tau and C_D: C_D has
bounded series tails and needs interval evaluation; useful tau digits need
better moderate-gap margins; gamma calls for its separate LCA-height estimate.

## Height-5 computation and reproduction

At each insertion, the available vertices at depth d number
2*r_(d-1)-r_d, and each has subtree size 2^(h-d+1)-1. Multiplying those numbers
and dividing by n-j is the exact uniform-heap depth transition probability.
The DP aggregates by the current-depth/target-depth matrix. It stops after
2^h-1 labels: all remaining labels belong to the last target level, so the
last column is determined by the level sizes. Thus it avoids enumerating
individual ideals or the final rank block. The total rational probability
is checked at every step.

At h=5 there are 33,838 terminal matrices and at most 35,851 DP states.
Each matrix is optimized by exact simple-cycle decomposition after cancelling
reciprocal two-cycles, and compared with the specified greedy planner. The
gap distribution is exactly P(R_5-S_5=0)=1. The mean optimum is
1676168392714721931450732557/174392586840093308276990400, agreeing with the
previously committed full-tree enumeration. Heights 1..4 also agree with the
reviewer's independently implemented ideal DP. These are author reproduction
checks, not a new numbered review pass or a proof for unbounded height.


## P1 Section 2: author check recorded 2026-11-05

Source: [reviewer proposal P1 and its addenda on main](https://github.com/raemr/heap-level-inversions/blob/76067b6272a69de2467e19aadeb674f433889721/notes/adversarial-review/2026-11-05-P1-exact-excess-characterization.md).
This is a check of the stated deterministic proof, not a numbered review pass
or a claim of external independence. Author and reviewer are instances of the
same model and may share blind spots.

Let A' be the reciprocally cancelled matrix. Cancellation preserves S-D by
repair-localization Section 1. Every simple directed cycle has excess
up(c)-1>=0. In an optimal decomposition, retaining just the cycles meeting a
bad unit gives an admissible W, so the minimum W-cost is at most S-D.
Conversely, for any admissible W, the remainder A'-W is nonnegative and
balanced because whole cycles were removed. It has no reciprocal pair and
no long downward edge. The cut-balance interval-cycle decomposition from
transport-sign Section 3 applies and gives zero excess for this remainder.
Combining the two decompositions bounds S-D above by W's cost. The two
inequalities prove P1 Section 2, including the case beta=0 and empty W.

The capacity condition is essential in the second direction. This proof does
not justify discarding capacity usage from a dynamic-programming state, and
no FPT or expected-time claim is inferred from exactness. The claimed
2^beta poly(h) runtime has been withdrawn in P1 addendum 2. The new
exponential-moment note gives a reproducible proof of exponential growth,
stronger than that addendum's Monte Carlo/Gaussian heuristic; it was
reviewed in AI pass 16 (no gap found) and is recorded under its own author reproduction commands above.
