"""Explicit finite formulas, distinguished from recurrences and asymptotics.

Run: python3 closed_forms.py --verify > repair/results/closed-forms.json
Standard library only. Node rank tails and means work on any complete binary
shape. The I-mean and level-misplacement formulas below use perfect trees.
"""
from pathlib import Path
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json
from math import comb


def survival_coefficients(rates):
    """Finite product coefficients for sums of distinct exponential rates."""
    result = []
    for rate in rates:
        coefficient = Fraction(1)
        for other in rates:
            if other != rate:
                coefficient *= Fraction(other, other - rate)
        result.append(coefficient)
    return tuple(result)


def rank_tail(n, rates, k):
    """P(label at the path endpoint > k), for integer 0<=k<=n."""
    if not 0 <= k <= n:
        raise ValueError('k must lie in 0,...,n')
    return sum((a * Fraction(comb(n - k, t), comb(n, t))
                for t, a in zip(rates, survival_coefficients(rates)) if t <= n - k), Fraction(0))


def rank_mean(n, rates):
    product = Fraction(1)
    for t in rates:
        product *= Fraction(t, t + 1)
    return (n + 1) * (1 - product)


def vertex_path_rates(n, v):
    sizes = [1] * n
    for w in range(n - 1, 0, -1):
        sizes[(w - 1) // 2] += sizes[w]
    path = []
    while True:
        path.append(sizes[v])
        if v == 0:
            break
        v = (v - 1) // 2
    return tuple(path)


@lru_cache(None)
def finite_race_product(r, s, K):
    """P(independent path starting at s finishes before path starting at r)."""
    rates_r = tuple((1 << (j + 1)) - 1 for j in range(r, K + 1))
    rates_s = tuple((1 << (j + 1)) - 1 for j in range(s, K + 1))
    total = Fraction(0)
    for rate, coefficient in zip(rates_r, survival_coefficients(rates_r)):
        product = Fraction(1)
        for other in rates_s:
            product *= Fraction(other, other + rate)
        total += coefficient * product
    return total


def inversion_mean(h):
    return sum((2 ** (h + K - r - s) * finite_race_product(r, s, K)
                for K in range(h) for r in range(1, K + 1) for s in range(r)), Fraction(0))


def level_means(h):
    n = (1 << (h + 1)) - 1
    correct = Fraction(0)
    downward = Fraction(0)
    for s in range(h + 1):
        rates = tuple((1 << (j + 1)) - 1 for j in range(s, h + 1))
        count = 1 << (h - s)
        lo, hi = count - 1, 2 * count - 1
        upper_tail = rank_tail(n, rates, hi)
        correct += count * (rank_tail(n, rates, lo) - upper_tail)
        downward += count * upper_tail
    return n - correct, downward


def verify():
    from repair.arbitrary_swaps import is_heap, perfect_words
    from inversions.heap_level_inversions import perfect_mean_by_pairs
    vertex_checks = 0
    for n in range(1, 9):
        hist = [Counter() for _ in range(n)]
        count = 0
        for a in permutations(range(1, n + 1)):
            if is_heap(a):
                count += 1
                for v, value in enumerate(a):
                    hist[v][value] += 1
        for v in range(n):
            rates = vertex_path_rates(n, v)
            assert rank_mean(n, rates) == Fraction(sum(k * c for k, c in hist[v].items()), count)
            assert rank_mean(n, rates) == sum(rank_tail(n, rates, k) for k in range(n))
            for k in range(n + 1):
                assert rank_tail(n, rates, k) == Fraction(sum(c for label, c in hist[v].items() if label > k), count)
                vertex_checks += 1
    for h in range(4):
        n = (1 << (h + 1)) - 1
        total = total_m = total_d = 0
        for w, count in perfect_words(h):
            m = d = 0
            for rank, current_depth in enumerate(w, 1):
                target_depth = rank.bit_length() - 1
                m += current_depth != target_depth
                d += current_depth < target_depth
            total += count
            total_m += count * m
            total_d += count * d
        assert level_means(h) == (Fraction(total_m, total), Fraction(total_d, total))
    for n in range(2, 9):
        # On a chain every rank is deterministic; on a star every leaf is
        # uniform on 2,...,n. These test the formula outside binary shapes.
        for depth in range(n):
            rates = tuple(range(n, n - depth - 1, -1))
            for k in range(n + 1):
                assert rank_tail(n, rates, k) == int(depth + 1 > k)
        for k in range(n + 1):
            assert rank_tail(n, (n, 1), k) == Fraction(n - max(k, 1), n - 1)
    for h in range(8):
        assert inversion_mean(h) == perfect_mean_by_pairs(h, exact=True)
    stored = json.load(open(Path(__file__).parent/'results/arbitrary-swaps.json'))
    for row in stored['exact_distributions']:
        M, D = level_means(row['height'])
        assert M == Fraction(row['E_M'])
        assert D <= Fraction(row['E_S'])
    return {'all_heap_node_rank_tails_through_n': 8,
            'node_threshold_checks': vertex_checks,
            'weighted_depth_word_checks_through_n': 15,
            'inversion_mean_independent_race_heights': list(range(8)),
            'misplacement_mean_matches_matrix_DP_through_n': 63}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify', action='store_true')
    ap.add_argument('--max-height', type=int, default=8)
    args = ap.parse_args()
    rows = []
    for h in range(args.max_height + 1):
        n = (1 << (h + 1)) - 1
        M, D = level_means(h)
        I = inversion_mean(h)
        rows.append({'height': h, 'n': n, 'E_I_exact': str(I),
                     'E_M_exact': str(M), 'E_D_exact': str(D),
                     'E_M_over_n_decimal': float(M / n), 'E_D_over_n_decimal': float(D / n)})
    print(json.dumps({'checks': verify() if args.verify else None, 'finite_formulas': rows}, indent=2))
