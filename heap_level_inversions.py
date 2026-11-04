#!/usr/bin/env python3
"""Exact cross-level inversion distributions and moments for binary min-heaps.

For distinct labels on a fixed complete tree, count pairs (u,v) with
 depth(u) < depth(v) and label(u) > label(v). The law is uniform over valid
heap labelings. Frontier states support incomplete final levels.

See notes/definitions-and-recurrence.md for the recurrence and README.md for
results, references, and reproduction commands. Standard library only.
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import factorial


def shape_data(n: int):
    if n < 1:
        raise ValueError("n must be positive")
    height = n.bit_length() - 1
    widths = [min(2**d, n - (2**d - 1)) for d in range(height + 1)]
    types = []
    signatures = {}
    vertex_type = [0] * n
    for v in range(n - 1, -1, -1):
        depth = (v + 1).bit_length() - 1
        children = tuple(vertex_type[w] for w in (2*v+1, 2*v+2) if w < n)
        signature = (depth, children)
        if signature not in signatures:
            histogram = [0] * (height + 1)
            histogram[depth] = 1
            for child in children:
                for d, count in enumerate(types[child][2]):
                    histogram[d] += count
            signatures[signature] = len(types)
            types.append((depth, children, tuple(histogram)))
        vertex_type[v] = signatures[signature]
    initial = [0] * len(types)
    initial[vertex_type[0]] = 1
    return widths, types, tuple(initial)


def transitions(state, widths, types):
    """Yield (next_state, multiplicity, added_inversions)."""
    assigned = list(widths)
    for t, count in enumerate(state):
        if count:
            for d, remaining in enumerate(types[t][2]):
                assigned[d] -= count * remaining
    deeper = [sum(assigned[d+1:]) for d in range(len(widths))]
    for t, count in enumerate(state):
        if not count:
            continue
        depth, children, _ = types[t]
        new = list(state)
        new[t] -= 1
        for child in children:
            new[child] += 1
        yield tuple(new), count, deeper[depth]


def distribution(n: int):
    """Return coefficients of P_n(q), plus compressed state diagnostics."""
    widths, types, initial = shape_data(n)
    layer = {initial: [1]}
    states = 1
    peak_states = 1
    for _ in range(n):
        nxt = {}
        for state, poly in layer.items():
            for new, count, shift in transitions(state, widths, types):
                target = nxt.setdefault(new, [])
                needed = len(poly) + shift
                if len(target) < needed:
                    target.extend([0] * (needed - len(target)))
                for power, coeff in enumerate(poly):
                    target[power + shift] += count * coeff
        layer = nxt
        states += len(layer)
        peak_states = max(peak_states, len(layer))
    coefficients = layer[tuple(0 for _ in types)]
    return coefficients, {"states": states, "peak_states": peak_states}


def moments(n: int):
    """Exact (heap_count, sum I, sum I**2), without a full polynomial."""
    widths, types, initial = shape_data(n)
    layer = {initial: (1, 0, 0)}
    states = 1
    for _ in range(n):
        nxt = {}
        for state, (w, first, second) in layer.items():
            for new, count, shift in transitions(state, widths, types):
                a, b, c = nxt.get(new, (0, 0, 0))
                nxt[new] = (
                    a + count*w,
                    b + count*(first + shift*w),
                    c + count*(second + 2*shift*first + shift*shift*w),
                )
        layer = nxt
        states += len(layer)
    w, first, second = layer[tuple(0 for _ in types)]
    mean = Fraction(first, w)
    return {
        "n": n, "heaps": w, "mean": str(mean), "mean_float": float(mean),
        "variance": str(Fraction(second, w) - mean*mean),
        "mean_over_n_squared": float(mean / (n*n)), "states": states,
    }


def closed_counts(n: int):
    """Independent hook-length, LOH, and symmetry formulas."""
    widths, _, _ = shape_data(n)
    sizes = [1]*n
    symmetry = [0]*n
    tree_ids = [0]*n
    ids = {}
    for v in range(n-1, -1, -1):
        children = [w for w in (2*v+1, 2*v+2) if w < n]
        sizes[v] += sum(sizes[w] for w in children)
        child_ids = tuple(sorted(tree_ids[w] for w in children))
        if child_ids not in ids:
            ids[child_ids] = len(ids)
        tree_ids[v] = ids[child_ids]
        symmetry[v] = sum(symmetry[w] for w in children)
        if len(children) == 2 and tree_ids[children[0]] == tree_ids[children[1]]:
            symmetry[v] += 1
    hook_product = 1
    for s in sizes:
        hook_product *= s
    loh = 1
    for width in widths:
        loh *= factorial(width)
    m = widths[-1]
    deepest_symmetry = m - m.bit_count()
    return {
        "heaps": factorial(n)//hook_product, "LOHs": loh,
        "deepest_symmetry_points": deepest_symmetry,
        "deepest_group_size": 2**deepest_symmetry,
        "all_symmetry_points": symmetry[0], "full_group_size": 2**symmetry[0],
    }


def brute_distribution(n: int):
    """Independent factorial enumeration; intended only for n <= 8."""
    depths = [(i+1).bit_length()-1 for i in range(n)]
    hist = Counter()
    for a in permutations(range(1, n+1)):
        if any(a[(i-1)//2] > a[i] for i in range(1, n)):
            continue
        inv = sum(depths[u] < depths[v] and a[u] > a[v]
                  for u in range(n) for v in range(n))
        hist[inv] += 1
    return [hist[k] for k in range(max(hist)+1)]


def perfect_mean_by_pairs(height: int, exact: bool = True):
    """Mean via exponential races, using O(height**5) arithmetic operations.

At any frontier root v, choose it with probability subtree_size(v)/remaining_n.
This produces a uniform heap labeling by the forest hook-length formula.
Equivalently, newly available vertices get independent exponential clocks
with rate equal to their original subtree size. For incomparable u,v their
shared ancestor clocks cancel; compare the independent remaining path sums.
For LCA depth a and node depths d<e the pair count is 2**(d+e-a-1).

This also gives E[I]=Theta(n**2) for perfect binary trees as height grows:
there are Theta(n**2) incomparable pairs at depths h-1,h. The shallower
remaining path contains an Exp(3) clock, while the deeper path's expected
duration is at most sum(k>=1)1/(2**k-1)<2. Independence and Markov give
P(deeper precedes shallower)>=exp(-12)/2 by comparing both durations with 4.
The upper bound I<=n*(n-1)/2 is immediate. The constant is deliberately crude.
"""
    number = Fraction if exact else lambda a, b=1: a / b

    @cache
    def race(a, d, e, i=0, j=0):
        # a=LCA depth; d,e=endpoint depths; i,j=completed path phases.
        if i == d-a:
            return number(0)
        if j == e-a:
            return number(1)
        rate_u = 2**(height-a-i)-1
        rate_v = 2**(height-a-j)-1
        return (number(rate_u, rate_u+rate_v)*race(a,d,e,i+1,j)
                + number(rate_v, rate_u+rate_v)*race(a,d,e,i,j+1))

    result = number(0)
    for a in range(height):
        for d in range(a+1, height):
            for e in range(d+1, height+1):
                result += 2**(d+e-a-1) * race(a,d,e)
    return result


def verify():
    for n in range(1, 9):
        p, _ = distribution(n)
        assert p == brute_distribution(n), n
    for n in range(1, 32):
        p, _ = distribution(n)
        expected = closed_counts(n)
        assert sum(p) == expected["heaps"], n
        assert p[0] == expected["LOHs"], n
        assert all(c % expected["deepest_group_size"] == 0 for c in p), n
        assert all(c % expected["full_group_size"] == 0 for c in p), n
        result = moments(n)
        first = sum(i*c for i,c in enumerate(p))
        second = sum(i*i*c for i,c in enumerate(p))
        assert result["mean"] == str(Fraction(first, sum(p))), n
        assert result["variance"] == str(Fraction(second, sum(p)) - Fraction(first, sum(p))**2), n
        if n & (n+1) == 0:
            assert perfect_mean_by_pairs(n.bit_length()-1) == Fraction(first, sum(p)), n
    print("Verified: brute force n=1..8; independent formulas and moments n=1..31.", file=sys.stderr)


def main():
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--polynomial-n", type=int, default=31)
    parser.add_argument("--moments-n", type=int, default=127)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        verify()
    for n in (5, 7, 15, args.polynomial_n):
        p, info = distribution(n)
        counts = closed_counts(n)
        mean = Fraction(sum(i*c for i,c in enumerate(p)), sum(p))
        print(json.dumps({"n": n, **counts, **info, "degree": len(p)-1,
                          "mean": str(mean), "coefficients": p}))
    for h in range(2, args.moments_n.bit_length()):
        n = 2**(h+1)-1
        if n <= args.moments_n:
            print(json.dumps(moments(n)))
    for h in (7, 9, 12, 16, 20):
        n = 2**(h+1)-1
        mean = perfect_mean_by_pairs(h, exact=False)
        print(json.dumps({"method": "pair_clock_float", "n": n,
                          "mean": mean, "mean_over_n_squared": mean/(n*n)}))


if __name__ == "__main__":
    main()
