# Limits of sorting and concatenating reference levels

Status: proved quartic inversions and linear live-list overlap for one reference-level representation; no general sorting lower bound.

The [near-affine sorting construction](sumset-monotone-gaps.md) generates
entries by reference level ell=q_i+j, where q_i is the bounded quotient of
X_i by the endpoint slope d (relative to the cluster origin). This note asks
whether simply repairing the concatenation, or using the exact next unseen
minimum, removes its remaining merge cost. The following family defeats
those two specific approaches while remaining easy for a different method.

## Witness and proof

For n>=2 set

    X_i=(n-1)i+i^2/(8n^2),    Y_j=j^2,    0<=i,j<n.

Both axes are strictly convex and increasing. All sums are distinct: their
integer parts are (n-1)i+j^2, while row remainders i^2/(8n^2) are distinct
and lie in [0,1/8). Within a row, the square columns are distinct.

Y's endpoint slope is d=n-1, and X has q_i=i. Its reference level is
therefore ell=i+j. Sort each level internally, then concatenate levels in
increasing ell. Consider n=32m and the two rectangles of indexed entries

    B:  0<=i<m,       29m<=j<30m,
    A: 16m<=i<17m,    16m<=j<17m.

Every B entry is generated earlier: its level is at most 31m-2, whereas
every A level is at least 32m. Yet every B value exceeds every A value:

    min B >= 841m^2,
    max A < (32m-1)*17m + (17m)^2 + 1/8
          = 833m^2-17m+1/8 < 841m^2.

Each rectangle contains m^2 entries. Hence the concatenation has at least
m^4=n^4/32^4 inversions. Its trivial upper bound is O(n^4), proving quartic
worst-case growth along this family. Any repair that resolves inversions
one adjacent transposition at a time consequently requires Omega(n^4)
steps. This says nothing against block moves, radix sorting or other global
methods.

The same rectangles prove a genuine live-list obstruction. Immediately after
level 31m-2 has been generated, all B entries have appeared but all A entries
are still unseen. No B entry can yet be emitted, since some future A entry
is smaller. B occupies every level from 29m through 31m-2, totaling 2m-1
distinct level lists. Thus even the exact frontier has

    omega >= 2m-1 = n/16-1 = Omega(n).

Since W=O(n), this family has omega=Theta(n). The logarithm is therefore
not removable from the *bound* merely by sharpening the emission frontier.
It is still not a sorting lower bound: the lattice method sorts the same input in
O(n^2) by exploiting a different representation.

## Evidence and reproduction

```sh
python3 -m xy.sumset_merge_obstructions --verify
```

[Implementation](../sumset_merge_obstructions.py) checks inversion counts
independently by a quadratic counter through n=12, verifies rectangle
witnesses, and compares the full outputs against direct Cartesian sorting
and the lattice sorter through n=256. See
[results](../results/sumset-merge-obstructions.json).

At n=128, the 16,384 outputs have 6,413,500 inversions in their level
concatenation. At n=256, the counts are 65,536 and 105,013,550. The rectangle
bound proves the exponent; the larger finite counts are diagnostics. Exact
frontier checks and costs remain in the near-affine note.
