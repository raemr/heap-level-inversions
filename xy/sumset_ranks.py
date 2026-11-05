"""Exact rank certificates and prediction repair for Cartesian sums.

The oracle used in verification is computed by sorting: it is a test fixture,
not a proposed fast rank algorithm. All mathematical checks use integers or
Fractions. See notes/sumset-rank-certificates.md for costs and limitations.
"""
from bisect import bisect_right
from fractions import Fraction as Q
from heapq import heapify, heappop, heappush
from itertools import combinations_with_replacement, permutations, product
import argparse
import json
import random


def rank_count(x, y, t):
    """Count sums <= t in O(len(x)+len(y)) for sorted axes."""
    j = len(y) - 1
    count = 0
    for a in x:
        while j >= 0 and a + y[j] > t:
            j -= 1
        count += j + 1
    return count


def block_endpoints(a, size):
    return [(a[i], a[min(i + size, len(a)) - 1],
             min(size, len(a) - i)) for i in range(0, len(a), size)]


def rank_bracket(xblocks, yblocks, t):
    """Endpoint bracket. Direct O(m_x*m_y) reference evaluation."""
    lower = upper = 0
    for xl, xu, wx in xblocks:
        for yl, yu, wy in yblocks:
            lower += wx * wy * (xu + yu <= t)
            upper += wx * wy * (xl + yl <= t)
    return lower, upper


def repair_predictions(values, predictions, error):
    """Sort distinct keys given integer zero-based rank predictions, error <= D.

    Counting scatter takes O(N); a (2D+1)-entry heap finishes in
    O(N log(D+2)). This function assumes the supplied certificate is valid.
    """
    n = len(values)
    if len(predictions) != n or error < 0:
        raise ValueError('invalid prediction certificate')
    if not n:
        return [], 0
    buckets = [[] for _ in values]
    for value, pred in zip(values, predictions):
        buckets[min(n - 1, max(0, pred))].append(value)
    scattered = [v for bucket in buckets for v in bucket]
    width = min(n, 2 * error + 1)
    heap = scattered[:width]
    heapify(heap)
    answer = []
    for value in scattered[width:]:
        answer.append(heappop(heap))
        heappush(heap, value)
    while heap:
        answer.append(heappop(heap))
    return answer, width


def indistinguishable_maxima(n, size):
    """Two inputs with identical block maxima but rank gap n*(size-1)."""
    if n % size:
        raise ValueError('size must divide n')
    first = [Q(i, 10 * size * n) for i in range(size - 1)]
    tail = [Q(2)] + [Q(3 + i) for i in range(n - size)]
    xlo = first + tail
    xhi = [v + 1 for v in first] + tail
    y = [Q(j, 10 * n) for j in range(n)]
    return xlo, xhi, y, Q(1, 2)


def mundhra_advances(n):
    """Literal Algorithm 1 scanning count; ignores Python insertion overhead."""
    z, ip, advances = [], 0, 0
    for i in range(n):
        cp = ip
        for j in range(n):
            value = i + n * j
            while cp < len(z) and z[cp] <= value:
                cp += 1
                advances += 1
            z.insert(cp, value)
            if i + 1 < n and value <= i + 1:
                ip = cp
    assert z == list(range(n * n))
    return advances


def verify():
    bracket_checks = repair_checks = projection_lower_checks = 0
    # Duplicates, negative values and jumps at endpoints are included.
    for n in range(1, 5):
        axes = list(combinations_with_replacement((-1, 0, 2), n))
        for x, y in product(axes, repeat=2):
            sums = sorted(a + b for a in x for b in y)
            thresholds = sorted(set(sums + [s - Q(1, 2) for s in sums]))
            for t in thresholds:
                exact = bisect_right(sums, t)
                assert rank_count(x, y, t) == exact
                for size in range(1, n + 1):
                    lo, hi = rank_bracket(block_endpoints(x, size),
                                          block_endpoints(y, size), t)
                    assert lo <= exact <= hi
                    assert exact - lo <= 2 * n * (size - 1)
                    assert hi - exact <= 2 * n * (size - 1)
                    bracket_checks += 1
    # Exhaust all predictions and input permutations through N=4.
    for n in range(1, 5):
        for preds in product(range(n), repeat=n):
            d = max(abs(preds[r] - r) for r in range(n))
            for values in permutations(range(n)):
                result, _ = repair_predictions(values, [preds[r] for r in values], d)
                assert result == list(range(n))
                repair_checks += 1
    rng = random.Random(412)
    for n in (7, 31, 100):
        for d in (0, 1, 3, n):
            values = list(range(n))
            rng.shuffle(values)
            preds = [r + rng.randint(-d, d) for r in values]
            assert repair_predictions(values, preds, d)[0] == list(range(n))
            repair_checks += 1
    for n in range(1, 33):
        for size in range(1, n + 1):
            if n % size:
                continue
            xlo, xhi, y, t = indistinguishable_maxima(n, size)
            maxima = lambda x: [(u, w) for _, u, w in block_endpoints(x, size)]
            assert maxima(xlo) == maxima(xhi)
            assert rank_count(xlo, y, t) - rank_count(xhi, y, t) == n * (size - 1)
            for x in (xlo, xhi):
                assert len(set(a + b for a in x for b in y)) == n * n
            projection_lower_checks += 1
    counterexamples = []
    for n in (4, 8, 16, 32, 64):
        advances = mundhra_advances(n)
        assert advances == (n ** 3 + n) // 2 - 1
        counterexamples.append({'n': n, 'advances': advances,
                                'claimed_total_comparison_bound': 2 * n * n})
    return {'bracket_checks': bracket_checks, 'repair_checks': repair_checks,
            'maxima_only_lower_bound_checks': projection_lower_checks,
            'mundhra_counterexamples': counterexamples}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    print(json.dumps(verify(), indent=2))
