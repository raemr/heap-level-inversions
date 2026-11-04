# Variance experiments and a uniform sampler

Update: the order Theta(n^3) is now proved in
[sharp-variance-order.md](sharp-variance-order.md). The subsequent
[block proof](variance-limit.md) gives a limiting coefficient and CLT. The experimental results below are independent diagnostics.

Status: exact finite calculations plus Monte Carlo evidence. The sampling
results do not prove a variance asymptotic or normality.

## Integer-only sampling

On a perfect b-ary tree, let r_d be the number of assigned vertices at depth d.
After the root is assigned, the available frontier count at depth d is
a_d=b r_{d-1}-r_d. Each such vertex roots a subtree of size
t_d=(b^{h-d+1}-1)/(b-1). With N vertices remaining,

$$\Pr\{\text{next assigned depth}=d\mid r\}=a_dt_d/N.$$

This follows from the uniform-heap frontier rule t_v/N. The frontier subtrees
partition the remaining vertices, so sum_d a_d t_d=N. Draw an integer uniformly
from 0,...,N-1 and select a depth using these integer weights. Its contribution
to I is sum_{j>d}r_j. The identity of the particular frontier vertex can be
discarded because both future level counts and the statistic depend only on r.

This samples the marginal law of I for uniform valid heaps, without building
an array or using floating-point clocks. Standard Floyd heap construction on
a uniform random permutation is also uniform; see the
[equal-fiber proof and correction](heapify-uniformity.md).
It uses O(h) memory and at most O(nh) arithmetic operations per sample. The
seeded implementation uses Python's pseudorandom integer generator.

Verification integrates the transition law with exact fractions and compares
the full distribution with the counting DP through n=15 for binary perfect
trees. It also exhausts all 7! integer-ticket sequences for the actual seven-node
sampler and checks their resulting frequencies exactly. Ternary-tree moments
are independently compared at height 2. There are no probabilistic pass/fail
tests of whether a sample happened to be close to the expected mean.

## Results

Exact counting extends through n=255. The exact variance divided by n^3 is

| n | Var(I)/n^3 |
|---:|---:|
| 31 | 0.0027273685 |
| 63 | 0.0030226314 |
| 127 | 0.0031810092 |
| 255 | 0.0032635890 |

The larger runs use 2,000 samples per size. Estimated standard errors use the
sample fourth central moment; they are approximate, not certified intervals.

| n | Sample variance / n^3 | Approximate standard error |
|---:|---:|---:|
| 255 | 0.00324244 | 0.00010363 |
| 1,023 | 0.00344541 | 0.00010747 |
| 4,095 | 0.00321974 | 0.00010077 |
| 16,383 | 0.00332433 | 0.00010001 |

All four sample means are within 1.8 estimated standard errors of the means
computed by finite-tree pair probabilities. This is a diagnostic, not a proof
of sampler correctness. The exact distribution checks carry that role.

These results are consistent with Var(I)~v n^3, perhaps with v near 0.0033.
The samples alone do not identify v, establish convergence of the ratio, or
establish Gaussian fluctuations. Separately, the sharp variance proof gives
Theta(n^3), including the upper bound 16n^3.

## Reproduce

```sh
python3 concentration.py --verify --max-height 7 > results/concentration.json
python3 sample_inversions.py --verify > results/variance-samples.json
```

The second command uses the fixed default seed 20261104, adds the height to
give each run a separate seed, and records the seed in every result. Formula
evaluations for mean diagnostics use floating-point arithmetic; the sampling
transition weights and accumulated inversion counts use integers.

The logarithm has been removed analytically, and the subsequent block argument
identifies the limiting coefficient and Gaussian law. The samples do not form
part of either proof.
