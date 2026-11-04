#!/usr/bin/env python3
"""Exact cross-level inversion counts for uniformly labeled complete binary heaps.

Distinct labels are 1..n; the root is a minimum. An inversion is a pair (u,v)
with depth(u)<depth(v) but label(u)>label(v). It ignores same-level order.
P_n(q) sums q**I over all valid heap labelings of the fixed complete shape.

Core idea: assign labels in increasing order. The assigned vertices form an
ancestor-closed set. Adding a vertex at depth d contributes the number of
already assigned vertices deeper than d. Equivalent frontier subtrees can be
merged into one state; choosing one of c identical available roots has c choices.

For a perfect tree this reduces to level counts r_d. There are
2*r_(d-1)-r_d available vertices at depth d, and the transition weight is
(2*r_(d-1)-r_d) * q**sum(r_j for j>d).

The compressed frontier method below also handles incomplete last levels.
Results are exact Python integers and fractions. These are derivations and
computations for this investigation, not a claim of literature novelty.

FIRST RESULTS (2026-11-04)
--------------------------
P_5(q) = 4 + 2q + 2q**2.
P_7(q) = 48 + 24q + 8q**2.
P_15(q) has degree 18 and coefficients given by --polynomial-n 15.
E[I] at n=7,15,31,63,127 is respectively
1/2, 159/40, 75059/3520, 41063288577/418401280,
3442611094618653/8180581826560.
Exact expectations are for uniformly random VALID heaps, not Floyd heapify
applied to uniformly random arrays (which need not give the same distribution).

The mean is Theta(n**2) along perfect trees; see perfect_mean_by_pairs for
the proof. Floating pair-race evaluation at n=2**21-1 gives E[I]/n**2
approximately 0.02754497818. The first pass only provided numerical evidence. The subsequent proof of
convergence and an exact series are in notes/limiting-mean.md; this decimal
is an approximation, and publication novelty remains unestablished.

The symmetry-point convention from the conversation counts only perfect
subtrees reaching the global bottom. For incomplete trees it can miss other
automorphisms: n=8 has zero such points but one symmetric 3-node subtree.
The program separately reports both group sizes. Each coefficient of P_n is
divisible by either group's size because automorphisms preserve depths and
act freely on distinct vertex labels. P_n(q)/|G| counts inversion-weighted
equivalence classes. It is not obtained by subtracting the number of points.

Do not assume log-concavity: P_15 has c1**2 < c0*c2, and also fails at c10.
Do not assume a direct ordinary q-hook product: P_7 is not palindromic,
unlike a q-shift of the recursively-labeled forest hook quotient.

LITERATURE CHECK AND SCOPE
--------------------------
1. Pennington, Kreitzberg, Lucke, Serang, Optimal construction of a
   layer-ordered heap (2020), arXiv:2007.13356, section 2.1.2 already uses
   product(layer_size!) and log(n!/product(layer_size!)) for lower bounds.
   https://arxiv.org/html/2007.13356v2
2. Hivert and Reiner, A multivariate inv hook formula for forests (2011
   preprint; Ramanujan Journal 2013), introduction states the ordinary
   inversion q-hook result for recursively labeled forests. Our statistic
   ignores same-level comparisons and uses depth order, so direct application
   has not been justified; multivariate specializations need further study.
   https://www.lri.fr/~hivert/PAPER/qthook.pdf
3. Cai et al., Inversions in Split Trees and Conditional Galton-Watson Trees
   (AofA 2018) counts ancestor-descendant inversions under arbitrary uniform
   vertex labels. That statistic is identically zero on min-heaps; ours counts
   different-depth incomparable pairs under uniform valid heap labelings.
   https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.AofA.2018.15
4. Hu, van Melkebeek, Morgan, Lower Bound Techniques in the Comparison-Query
   Model and Inversion Minimization on Trees (2024 revision, ECCC TR22-158)
   minimizes leaf-order inversions via branch orderings. Our cross-level count
   is invariant under branch swaps, so this is a related but different problem.
   https://eccc.weizmann.ac.il/report/2022/158/
5. Serang, Optimally selecting the top k values from X+Y with layer-ordered
   heaps (2021), arXiv:2001.11607. Within-layer permutations preserve each
   Cartesian layer product and its min/max, so subtree permutations alone
   do not establish an algorithmic improvement. Rank-only inversion counts
   also do not determine comparisons of sums, which depend on numerical gaps.
   https://arxiv.org/abs/2001.11607

No exact literature match was established in this bounded search. Absence of
a match is not proof of originality. Next substantive targets: limiting
constant for the mean, variance/concentration, or a genuinely useful bound
for an explicitly specified heap-to-LOH conversion algorithm.

Run: python heap_level_inversions.py
     python heap_level_inversions.py --polynomial-n 31 --moments-n 127
     python heap_level_inversions.py --verify
Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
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
    original_symmetry = m - m.bit_count()
    return {
        "heaps": factorial(n)//hook_product, "LOHs": loh,
        "deepest_symmetry_points": original_symmetry,
        "deepest_group_size": 2**original_symmetry,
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
    print("Verified: brute force n=1..8; independent formulas and moments n=1..31.")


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
