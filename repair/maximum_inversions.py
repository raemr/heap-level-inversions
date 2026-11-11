"""Exact maximum cross-level inversions for complete binary min-heaps.

Reproduce: python3 maximum_inversions.py --verify
The extremizer labels a left-first preorder traversal by increasing ranks.
"""
import argparse
import json


def popcount_sum(m):
    """sum(k.bit_count() for k in range(m)), using binary blocks."""
    total = 0
    while m:
        k = m.bit_length() - 1
        block = 1 << k
        total += k * (block // 2) + (m - block)
        m -= block
    return total


def perfect_maximum(h):
    """Perfect binary tree of height h; h=-1 denotes the empty tree."""
    if h < -1:
        raise ValueError('height must be >= -1')
    n = (1 << (h + 1)) - 1
    return (n * (n + 5) - 3 * (n + 1) * (h + 1)) // 6


def maximum(n):
    if n < 0:
        raise ValueError('n must be nonnegative')
    if n == 0:
        return 0
    h = n.bit_length() - 1
    m = n - ((1 << h) - 1)
    return (perfect_maximum(h - 1) + m * ((1 << h) - 1 - h)
            - m * (m - 1) // 2 + popcount_sum(m))


def pair_bound(n):
    """Independent level-pair sum: sort descendant-group sizes decreasingly."""
    if n == 0:
        return 0
    total = 0
    h = n.bit_length() - 1
    for e in range(1, h + 1):
        width = min(1 << e, n - (1 << e) + 1)
        for d in range(e):
            block = 1 << (e - d)
            q, r = divmod(width, block)
            total += width * ((1 << d) - 1) - block * q * (q - 1) // 2 - q * r
    return total


def preorder_heap(n):
    a = [0] * n
    pending = [0] if n else []
    rank = 0
    while pending:
        v = pending.pop()
        rank += 1
        a[v] = rank
        for child in (2 * v + 2, 2 * v + 1):
            if child < n:
                pending.append(child)
    return a


def inversions(a):
    counts = [0] * len(a).bit_length()
    total = 0
    for v in sorted(range(len(a)), key=a.__getitem__):
        d = (v + 1).bit_length() - 1
        total += sum(counts[d + 1:])
        counts[d] += 1
    return total


def frontier_maximum(n):
    """Independent max-plus specialization of the existing frontier recurrence."""
    from inversions.heap_level_inversions import shape_data, transitions
    widths, types, initial = shape_data(n)
    states = {initial: 0}
    for _ in range(n):
        new = {}
        for state, score in states.items():
            for dest, multiplicity, gain in transitions(state, widths, types):
                new[dest] = max(new.get(dest, -1), score + gain)
        states = new
    return next(iter(states.values()))


def verify():
    from inversions.heap_level_inversions import brute_distribution, distribution
    for m in range(1025):
        assert popcount_sum(m) == sum(k.bit_count() for k in range(m))
    for n in range(1, 64):
        exact = maximum(n)
        assert frontier_maximum(n) == exact, n
        if n <= 31:
            poly, _ = distribution(n)
            assert len(poly) - 1 == exact and poly[-1] > 0, n
        if n <= 8:
            assert len(brute_distribution(n)) - 1 == exact, n
    for n in list(range(1, 1025)) + [2047, 4095, 8191]:
        a = preorder_heap(n)
        assert all(a[(v - 1) // 2] < a[v] for v in range(1, n))
        assert inversions(a) == maximum(n) == pair_bound(n), n
        if n & (n + 1) == 0:
            assert maximum(n) == perfect_maximum(n.bit_length() - 1)
    return {'brute_force_through': 8, 'distribution_degree_through': 31,
            'frontier_maximum_through': 63,
            'witnesses_through': 1024, 'larger_witnesses': [2047, 4095, 8191]}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--nodes', type=int, nargs='+', default=[1, 3, 5, 7, 8, 9, 10, 15, 31, 63, 127])
    args = parser.parse_args()
    result = {'checks': verify() if args.verify else None,
              'values': [{'n': n, 'maximum': maximum(n), 'preorder_heap': preorder_heap(n)}
                         for n in args.nodes]}
    print(json.dumps(result, indent=2))
