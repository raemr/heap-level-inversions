# An arithmetic-piece-sensitive full-sorting bound

Status: Proved O(n^2 log(r+1)) for verified arithmetic covers with charged discovery rules.

## Theorem

Suppose sorted Y, of length n, is covered by r disjoint arithmetic
subsequences, with every index occurring exactly once. Their lengths sum to
n; they need not be contiguous or share a common step. For arbitrary X of
length n, all n^2 labeled Cartesian sums can be sorted in

    O(n^2 log(r+1)) total time.

The bound includes sorting the axes, validating the cover, bounded quotient
searches, active-set bookkeeping, generating every sum and merging the streams.
It uses no real-valued floor or numerical-range assumption. A supplied cover
must be given explicitly; discovery is not an oracle in this theorem.

`sumset_progression_cover.py` also provides a fully automatic algorithm. After
sorting Y, it discovers two covers in O(n) work and uses the one with fewer
pieces. Hence the same bound holds with r equal to the number **actually
found**, without a promise on the input. It is O(n^2) for constant r and
O(n^2 log(n+1)) in the worst case. This is an adaptive restricted-structure
bound, not a quadratic arbitrary-input result.

## 1. Charge both generation and merging

Let the piece lengths be L_1,...,L_r. Each piece is sorted and its arithmetic
step is verified; original Y indices are retained for (sum,i,j) tie order.
Apply the [rectangular progression stream](sumset-one-progression.md) to X
and each piece. Its cost for piece b is

    O(n L_b + n log(n L_b+1)).

Summing gives O(n^2+n r log(n+1)), since L_b<=n. This is the reason the
stream uses logarithmic membership updates: charging O(n) per insertion
would add an unjustified O(n^2 r) term when pieces are short.

Merge the r generated streams with a binary heap of current heads. There are
n^2 output entries and at most two O(log(r+1)) queue operations per entry,
giving O(n^2 log(r+1)). For r=1, consume the stream directly.

There is no hidden excess from preprocessing. The function log(t+1)/t is
decreasing for t>0, so, for 1<=r<=n,

    r log(n+1) <= n log(r+1).

Thus n r log(n+1) is absorbed by n^2 log(r+1). Discovery, validation and
initial axis sorting are also absorbed. Simultaneous generators use O(n r)
auxiliary storage, in addition to the returned output; this is O(n) for
constant r and at most O(n^2) in the general case.

## 2. Contiguous pieces

Starting from the next unused entry, take the longest arithmetic prefix of
the remaining Y. Repeat. Testing consecutive gaps takes O(n) total comparisons,
and each index is placed into exactly one piece.

This greedy cover uses the minimum number of **contiguous** arithmetic pieces.
For an exchange proof, the first piece of any other partition ends no later
than the longest valid prefix. Extend that first piece to the greedy end.
Any intervening pieces disappear, and a possible remaining suffix of the
last intersected piece is still arithmetic. If extension enters another
piece, at least two old pieces are replaced by at most two; otherwise no
change is needed. The number of pieces does not increase. Repeat on the
remaining suffix. This does not optimize arbitrary interleaved covers.

The implementation checks this statement against an independent dynamic
program over all valid contiguous intervals on small gap sequences.

## 3. Periodic gaps give interleaved pieces

Let g_j=Y_(j+1)-Y_j. Find the shortest finite-word period p of the gap
sequence: g_(j+p)=g_j whenever both entries exist. Compute the prefix-function
table by the classical Knuth-Morris-Pratt method. If the gap word has length
m>0 and its longest proper border has length b, its least period is m-b.
Indeed, a border of length m-p is exactly the set of equalities defining
period p. No divisibility of m by p is required.

For a p-periodic gap sequence,

    Y_(j+p)-Y_j = D,

with D equal to the sum of any p consecutive gaps for which the expression
is defined. Moving that window by one changes its sum by g_(j+p)-g_j=0.
Consequently the p index classes j mod p are arithmetic subsequences, each
with step D. Single-element subsequences need no step. The n=1 case is one
singleton piece. Materializing and validating the cover takes O(n) work.

The algorithm compares this cover with the greedy contiguous one and uses
fewer pieces, breaking ties in favor of the contiguous cover. It does not
claim to discover a globally smallest arbitrary progression cover.

In particular, if the **sorted** Y has a fixed-period gap pattern, arbitrary
X+Y sorting is quadratic. This includes sorted

    Y_j = y_0+j*d+epsilon_(j mod p)

for fixed p, provided the values are nondecreasing. The magnitudes of the
periodic errors need no separate bound once that sortedness condition holds.

## 4. What the perturbation examples establish

[The stability note](sumset-progression-stability.md) proves that tiny alternating
errors can force Theta(n^3) pair-order reversals between successive reference
levels. Nevertheless the gap word has period 2, so this algorithm sorts that
same family in O(n^2) total time. It does not process reversals one by one.

The same note supplies a different family,

    Y_j=j+epsilon*j^2/n^2,    0<epsilon<1/2,

with no three-term arithmetic progression anywhere. **Every** exact
arithmetic cover therefore needs at least ceil(n/2) pieces, even though the
perturbation amplitude is less than epsilon and its second differences are
only 2*epsilon/n^2. Pairing adjacent entries attains this lower bound.
Thus neither small amplitude nor smoothness guarantees a small exact cover.

This is a limitation of the cover parameter, not a general sorting lower
bound or proof that all algorithms must pay a logarithm. Our stated bound
retains the logarithm for that family. Generalizing further requires a
different way of sharing order or a repair bound for approximate pieces.

## 5. Reproduction and measured work

Run `python3 -m xy.sumset_progression_cover` to regenerate
`xy/results/sumset-progression-cover.json`.

Checks include 1,093 gap-sequence structures, with periods compared to direct
search and contiguous piece counts compared to independent dynamic programming;
6,651 exact full-sort cases across all three discovery modes; 15 supplied-cover
cases; and rejection of five malformed or non-arithmetic covers. Outputs,
ties, total emission, level visits and insertion counts are independently
checked. Diagnostics include periodic, piecewise, duplicate-rich and
unstructured inputs.

At n=128, each run emits 16,384 entries:

| Input | Discovered r | Cover | Charged value comparisons |
|---|---:|---|---:|
| One progression | 1 | Contiguous | 4,043 |
| Tiny alternating error | 2 | Periodic gaps | 22,582 |
| Three-period gap pattern | 3 | Periodic gaps | 41,431 |
| Two contiguous progressions | 2 | Contiguous | 22,526 |
| Unstructured integer input | 64 | Contiguous | 237,566 |

These counts include cover discovery and stream merging. The JSON separately
records heap writes, tree search/update steps, link writes, quotient arithmetic,
sorting writes and all outputs. No comparison with native sorting speed or
wall-clock speedup is inferred.

The prefix-function method is classical; see
[Knuth, Morris and Pratt (1977)](https://doi.org/10.1137/0206024).
The heap merge and dynamic remainder-order structures are also established
methods. The result here combines them with the preceding charged progression
stream; its prior-art status is governed by the repository's research status,
not by numerical tests.
