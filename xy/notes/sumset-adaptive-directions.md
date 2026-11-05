# Inferring and verifying an oblique batching direction

Status: Restricted charged direction certificate with explicit success and failure families.

Continuation: [one progression](sumset-one-progression.md) sorts arbitrary X
plus arithmetic Y in quadratic total time. It handles all two-progression
examples below, including the rejected family, by reusable remainder order.
The candidate-rule rejection remains a valid limitation of this algorithm.

The [fixed-palette obstruction](sumset-run-certificates.md#4-no-fixed-finite-palette-of-straight-line-batches-suffices)
depends on the allowed line directions being fixed independently of input.
This continuation implements a direction inferred from the axes, then checks
it before use. It escapes that obstruction on its explicit family and small
perturbations. It still fails on other arithmetic inputs. This is a restricted
quadratic algorithm, not a general X+Y sorting improvement or a novelty claim.

## 1. Candidate discovery without real-valued floor

Sort both axes. First use the cheap row/column range certificates from the
preceding note. If neither passes, put the axis with smaller span first,
calling the axes A,B and their indices u,v. Record whether this transposes
the original coordinates. If the smaller span is zero, use the row fallback.
Otherwise choose the largest integer q in 1,...,n-1 such that

    q * span(A) <= span(B).

Binary search over this bounded integer range uses O(log(n+1)) charged real
comparisons and integer-by-real multiplications. There is no division or
floor of the real span ratio. When the ratio exceeds n-1, q is capped at n-1;
this is only a candidate, and its certificate can fail. Correctness does not
depend on the spans being representative of individual gaps.

## 2. Certificate and emission

Partition the index square by

    k = u+qv,    0 <= k <= (q+1)(n-1).

On a line, increasing v by one decreases u by q, so the numerical increment
is

    (B_(v+1)-B_v) - (A_u-A_(u-q)).

Scan the n-q q-step gaps of A and the n-1 adjacent gaps of B. If every B gap
is greater than every q-step A gap, the line increases with v. If every B
gap is smaller, it increases as v decreases. The implementation also permits
equality when that orientation increases the **original row index**, preserving
the decorated tie order (sum,i,j). More explicitly:

| Canonical coordinates | Increasing-v certificate | Decreasing-v certificate |
|---|---|---|
| (u,v)=(i,j) | min gap(B) > max q-gap(A) | max gap(B) <= min q-gap(A) |
| (u,v)=(j,i) | min gap(B) >= max q-gap(A) | max gap(B) < min q-gap(A) |

These sufficient tests take O(n). If they fail, use row merging.

Otherwise the feasible v values for each k form an integer interval. Its
lower and upper bounds can be scanned monotonically as k increases: each
bound advances at most n-1 times over the entire scan. This avoids floor of
real values and even avoids per-line integer division by q. Each endpoint
then gives the minimum or maximum decorated sum on its line. Verify that
each line's maximum is less than the next line's minimum.

There are G=(q+1)(n-1)+1 nonempty groups because 1<=q<n: the intervals of
possible k for successive v overlap. Since q+1<=n, G<=N=n^2. Endpoint
verification therefore takes O(G+n)<=O(N) time, even when q grows with n.
If it succeeds, rescan the groups and emit their entries in the certified
orientation. Group descriptors are generated one at a time; they are not
stored as an O(G) list. This uses O(n) auxiliary storage, including the axes,
beyond the O(N) returned output.

If any endpoint check fails, discard this candidate and use the charged
global row-run merge. Failed certification costs at most O(N). Thus the
complete algorithm has the following guarantees, including axis sorting:

- Passed certificate: O(N) total work, including all N output writes.
- Failed certificate: O(N+rho log(n+1)), where rho is the sorted output's
  number of row runs; in particular O(N log(n+1)) in the worst case.

The method tries one direction inferred from spans. It does not choose the
best direction with knowledge of the sorted answer, and a failed certificate
does not imply that no other direction would work.

## 3. The fixed-palette obstruction family now passes

Take 1<=q<=n-2 and

    X_i=n i,    Y_j=(qn+1)j.

The span ratio is q+1/n, so the search recovers q exactly. Along a line
k=i+qj, the numerical sums are

    n k+j.

They increase with j, and their values lie in [nk,nk+n-1]. Consecutive lines
are therefore strictly ordered. The q-step X gaps are qn and the Y gaps
are qn+1, so internal orientation is also certified. Sorting takes O(N),
with G=(q+1)(n-1)+1 output batches. For q>=n-1, the earlier column-range
certificate handles the unperturbed family directly.

The preceding note proved that every fixed finite palette misses some fixed
q and needs N-O_q(n) batches on this family. There is no contradiction:
here q is inferred from the input, and the palette is not fixed. Moreover,
when q grows, G may itself be Theta(N); this algorithm still takes O(N)
because it certifies the order of the groups directly, without a logarithmic
queue operation per group. Batch count alone was never a time lower bound.

The tests also add exact rational perturbations

    X_i += (i mod 2)/(10n),    Y_j += (j mod 3)/(20n),

and swap the axes. In the tested range the same q and certificate survive.
The unperturbed internal differences and inter-group separation have slack,
so small perturbations are consistent with the sufficient inequalities.
No general random-input success probability is claimed.

## 4. A nearby family still defeats this one-candidate method

For n>=8, take

    X_i=2n i,    Y_j=(7n+1)j.

The candidate is q=3, from a span ratio 7/2+1/(2n). The within-line gap is
n+1, so internal order passes. But the group k=6 includes (i,j)=(0,2),
whose sum is 14n+2, while group k=7 includes (7,0), whose sum is 14n.
Thus the earlier group's maximum exceeds the later group's minimum. The
certificate must reject. These sums are distinct: they have form
n(2i+7j)+j, and equality first forces the same j modulo n, then the same i.

This is a counterexample to sufficiency of the candidate rule, not a lower
bound on more general direction inference. It suggests a next test using
two-coefficient lines p*i+q*j rather than only i+q*j. Discovering and validating
such a direction, enumerating its feasible lattice points, and handling
nonuniform gaps would all need to be charged. This extension is not
implemented or claimed here.

## 5. Implementation and evidence

`python3 -m xy.sumset_adaptive_runs` regenerates
`xy/results/sumset-adaptive-runs.json`. It imports the instrumented sorting,
range tests and run merge from `sumset_runs.py`.

Verification covers 6,375 exact small full-sort cases; 1,012 independent
checks that line enumeration partitions the whole square; 344 inferred-q
checks and 344 exact rational perturbation checks, in both axis orientations;
and 23 distinct-sum examples where the endpoint test correctly rejects.
Every returned order is compared to independent full sorting in the harness.

At n=128, N=16,384, the recorded counts are:

| Input family | Inferred q | Output batches | Key comparisons | Heap slot writes |
|---|---:|---:|---:|---:|
| X_i=n*i, Y_j=(3n+1)*j | 3 | 509 | 1,406 | 0 |
| X_i=n*i, Y_j=(7n+1)*j | 7 | 1,017 | 1,914 | 0 |
| X_i=n*i, Y_j=((n/2)n+1)*j | 64 | 8,256 | 9,153 | 0 |
| Rejected X_i=2n*i, Y_j=(7n+1)*j | 3 | 16,384 | 226,424 | 223,669 |

Each row also writes all N outputs. These key-comparison totals include axis
sorting, endpoint checks and any fallback merge; the JSON separately charges
direction discovery, gap comparisons, arithmetic, group visits, sum evaluation
and writes. They are not wall-time measurements or a complete scalar runtime
metric. Generic sampled integer inputs in the diagnostic fail the gap test;
no practical speedup over optimized sorting is established.

The advance is a checked example of how an input-dependent certificate can
escape the fixed-direction obstruction while retaining a fully charged
fallback. Its mathematical ingredients remain elementary. The arbitrary-real
full-sorting question and the heap-inversion paper are unchanged.
