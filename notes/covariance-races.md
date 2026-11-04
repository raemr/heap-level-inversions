# Exact covariances from joint path races

Write I=sum_e J_e over eligible shallower/deeper incomparable vertex pairs e.
Then

$$\operatorname{Var}(I)=\sum_e p_e+2\sum_{e<f}p_{ef}
-\left(\sum_e p_e\right)^2,$$

where p_ef is the probability that both inversion indicators equal one.

For fixed e=(u,v), f=(u',v'), retain the union of the root paths to their at
most four endpoints. All other clocks can be discarded: a vertex completion
time depends only on its ancestors' clocks. Retained clocks keep their ORIGINAL
full-tree subtree-size rates; recomputing rates from the pruned tree would be
incorrect. The common root clock can be discarded as a shared additive shift.

A state records which retained vertices have completed. Its frontier is the
set of retained vertices whose parents have completed. The next retained clock
to ring has probability equal to its rate divided by the sum of frontier rates.
This gives a finite rational recurrence:

- Return zero if a required shallower endpoint completes before its deeper one.
- Return one once every required deeper endpoint has completed without failure.
- Otherwise average successor probabilities using the frontier rate weights.

This handles shared endpoints and ancestor relationships between endpoints of
different pairs. It does not incorrectly assume that the two events are
independent. The state graph contains ancestors of up to four endpoints rather
than all possible heap labelings.

## Independent checks

`covariance_races.py` evaluates every pair of indicators separately and compares
the resulting exact moments with the level/frontier counting recurrence:

| Nodes | Eligible inversion pairs | Mean | Variance |
|---:|---:|---:|---:|
| 5 | 2 | 3/4 | 11/16 |
| 7 | 4 | 1/2 | 9/20 |
| 15 | 36 | 159/40 | 5095331/686400 |
| 31 | 212 | 75059/3520 | 42293847026385701/520533032448000 |

Every entry agrees exactly. The 31-node run visits 1,095,230 race states across
the separate calculations. This tests the joint-probability mechanism against
a different counting method; it is stronger evidence than merely comparing a
loose asymptotic bound with small variances.

```sh
python3 covariance_races.py --verify --nodes 5 7 15 31
```

## What remains for a limiting variance coefficient

The implementation is intentionally a direct enumeration over indicator pairs,
which is quartic in the vertex count before the per-race cost. It does not yet
compute a limiting coefficient. The next step is to classify four-endpoint
ancestry shapes and heights, sum their multiplicities, and control the limiting
covariance series. Overlap types and cancellations matter; the mean's single
LCA classification is insufficient. The exact race machinery is now available,
but the reduction and limit interchange remain to be proved.
