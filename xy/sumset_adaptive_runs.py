"""Infer and verify one oblique batching direction, with a charged fallback.

The candidate is found by comparisons against integer multiples of axis
spans, not by free floor on real values. Every candidate is then certified.
See notes/sumset-adaptive-directions.md. Standard library only.
"""
import argparse
import json
import random
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product

from .sumset_runs import _sort, _separated_axis, _merge_sequences


def _candidate(x, y, c):
    n = len(x)
    sx, sy = x[-1] - x[0], y[-1] - y[0]
    c['direction_subtractions'] += 2
    c['direction_comparisons'] += 1
    transposed = sx > sy
    small, large = (sy, sx) if transposed else (sx, sy)
    c['direction_comparisons'] += 1
    if small == 0:
        return None
    # Largest integer q in [1,n-1] for which q*small <= large.
    # n is an excluded index sentinel, not a claimed false value comparison.
    lo, hi = 1, n
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        c['direction_multiplications'] += 1
        c['direction_comparisons'] += 1
        if mid * small <= large:
            lo = mid
        else:
            hi = mid
    return lo, transposed


def _sequences(n, q, transposed, increasing_v):
    """Partition all pairs into u+q*v=k using monotone integer boundaries."""
    low = high = 0
    for k in range((q + 1) * (n - 1) + 1):
        while high + 1 < n and q * (high + 1) <= k:
            high += 1
        while k - q * low > n - 1:
            low += 1
        v = low if increasing_v else high
        dv = 1 if increasing_v else -1
        u, du = k - q * v, -q * dv
        if transposed:
            yield v, u, dv, du, high - low + 1
        else:
            yield u, v, du, dv, high - low + 1


def _bounds(axis, step, c):
    low = high = axis[step] - axis[0]
    c['gap_subtractions'] += 1
    for i in range(1, len(axis) - step):
        gap = axis[i + step] - axis[i]
        c['gap_subtractions'] += 1
        c['gap_order_comparisons'] += 2
        low, high = min(low, gap), max(high, gap)
    return low, high


def _certificate(x, y, q, transposed, key, c):
    a, b = (y, x) if transposed else (x, y)
    low_a, high_a = _bounds(a, q, c)
    low_b, high_b = _bounds(b, 1, c)
    c['gap_order_comparisons'] += 1
    # On a line, raising v by 1 lowers u by q. Allow equal numeric
    # differences only in the orientation that raises the original row.
    positive = low_b >= high_a if transposed else low_b > high_a
    if positive:
        increasing_v = True
    else:
        c['gap_order_comparisons'] += 1
        negative = high_b < low_a if transposed else high_b <= low_a
        if not negative:
            return None, 'gap_order_not_certified'
        increasing_v = False
    previous = None
    for i, j, di, dj, length in _sequences(len(x), q, transposed, increasing_v):
        c['certificate_groups_visited'] += 1
        first = key(i, j)
        last = key(i + (length - 1) * di, j + (length - 1) * dj)
        if previous is not None:
            c['oblique_boundary_comparisons'] += 1
            if previous >= first:
                return None, 'group_ranges_overlap'
        previous = last
    return increasing_v, None


def run(x, y):
    n = len(x)
    if not n or len(y) != n:
        raise ValueError('equal nonempty axes required')
    names = ('axis_comparisons axis_writes axis_boundary_comparisons '
             'direction_subtractions direction_multiplications direction_comparisons '
             'gap_subtractions gap_order_comparisons oblique_boundary_comparisons '
             'certificate_groups_visited sequence_descriptors heap_initial_entries '
             'heap_key_comparisons heap_slot_writes heap_pops heap_pushes '
             'gallop_key_comparisons run_batches largest_batch sum_evaluations output_writes')
    c = Counter({name: 0 for name in names.split()})
    x, y = _sort(x, c, 'axis'), _sort(y, c, 'axis')

    def key(i, j):
        c['sum_evaluations'] += 1
        return x[i] + y[j], i, j

    sequences = _separated_axis(n, False, key, c)
    path = 'row_concatenation'
    q, transposed, failure = None, None, None
    if sequences is None:
        sequences = _separated_axis(n, True, key, c)
        path = 'column_concatenation'
    if sequences is None:
        candidate = _candidate(x, y, c)
        if candidate is None:
            failure = 'zero_span'
        else:
            q, transposed = candidate
            increasing_v, failure = _certificate(x, y, q, transposed, key, c)
            if failure is None:
                sequences = _sequences(n, q, transposed, increasing_v)
                path = 'oblique_concatenation'
    out = []
    if sequences is not None:
        for i, j, di, dj, length in sequences:
            if path == 'oblique_concatenation':
                c['sequence_descriptors'] += 1
            c['run_batches'] += 1
            c['largest_batch'] = max(c['largest_batch'], length)
            for t in range(length):
                out.append(key(i + t * di, j + t * dj))
                c['output_writes'] += 1
    else:
        path = 'row_merge_fallback'
        sequences = [(i, 0, 0, 1, n) for i in range(n)]
        c['sequence_descriptors'] += n
        _merge_sequences(sequences, key, c, out)
    c['total_key_comparisons'] = sum(c[k] for k in (
        'axis_comparisons', 'axis_boundary_comparisons', 'oblique_boundary_comparisons',
        'heap_key_comparisons', 'gallop_key_comparisons'))
    return out, dict(path=path, inferred_q=q, transposed=transposed,
                     certificate_failure=failure, **c)


def verify():
    checks, paths, failures = 0, Counter(), Counter()
    for n in range(1, 5):
        axes = list(combinations_with_replacement((-2, 0, 1, 2, 3), n))
        for x, y in product(axes, repeat=2):
            answer, c = run(x[::-1], y[::-1])
            assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
            assert c['output_writes'] == n * n
            assert c['certificate_groups_visited'] <= n * n
            if c['path'] == 'oblique_concatenation':
                assert c['heap_pops'] == 0
            paths[c['path']] += 1
            failures[str(c['certificate_failure'])] += 1
            checks += 1
    partition_checks = 0
    for n in range(2, 24):
        for q in range(1, n):
            for transposed, increasing in product((False, True), repeat=2):
                pairs = []
                for i, j, di, dj, length in _sequences(n, q, transposed, increasing):
                    pairs.extend((i + t * di, j + t * dj) for t in range(length))
                assert sorted(pairs) == list(product(range(n), repeat=2))
                partition_checks += 1
    family_checks, perturbed_checks = 0, 0
    for n in range(5, 31):
        for q in range(1, min(n - 1, 8)):
            x = [n * i for i in range(n)]
            y = [(q * n + 1) * j for j in range(n)]
            for perturbed in (False, True):
                xx = [a + (Fraction(i % 2, 10 * n) if perturbed else 0) for i, a in enumerate(x)]
                yy = [b + (Fraction(j % 3, 20 * n) if perturbed else 0) for j, b in enumerate(y)]
                for a, b in ((xx, yy), (yy, xx)):
                    answer, c = run(a, b)
                    assert answer == sorted((v + w, i, j) for i, v in enumerate(a) for j, w in enumerate(b))
                    assert c['path'] == 'oblique_concatenation'
                    assert c['inferred_q'] == q
                    assert c['run_batches'] == (q + 1) * (n - 1) + 1
                    if perturbed:
                        perturbed_checks += 1
                    else:
                        family_checks += 1
    failure_checks = 0
    for n in range(8, 31):
        x, y = [2 * n * i for i in range(n)], [(7 * n + 1) * j for j in range(n)]
        answer, c = run(x, y)
        assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
        assert len({p[0] for p in answer}) == n * n
        assert c['inferred_q'] == 3
        assert c['certificate_failure'] == 'group_ranges_overlap'
        assert c['path'] == 'row_merge_fallback'
        failure_checks += 1
    assert all(paths[p] for p in ('row_concatenation', 'column_concatenation',
                                 'oblique_concatenation', 'row_merge_fallback'))
    return dict(exact_sort_checks=checks, integer_partition_checks=partition_checks,
                inferred_direction_checks=family_checks,
                rational_perturbation_checks=perturbed_checks,
                distinct_sum_overlap_fallback_checks=failure_checks,
                paths=dict(paths), failures=dict(failures))


def experiment():
    rng, rows = random.Random(906), []
    for n in (16, 32, 64, 128):
        families = {
            'uniform_integer': ([rng.randrange(10**8) for _ in range(n)],
                                [rng.randrange(10**8) for _ in range(n)]),
            'row_separated': ([n * i for i in range(n)], list(range(n))),
            'column_separated': (list(range(n)), [n * j for j in range(n)]),
            'unit_slope_distinct': ([n * i for i in range(n)], [(n + 1) * j for j in range(n)]),
            'slope_three_distinct': ([n * i for i in range(n)], [(3 * n + 1) * j for j in range(n)]),
            'slope_seven_distinct': ([n * i for i in range(n)], [(7 * n + 1) * j for j in range(n)]),
            'growing_slope_distinct': ([n * i for i in range(n)], [((n // 2) * n + 1) * j for j in range(n)]),
            'noninteger_ratio_distinct': ([2 * n * i for i in range(n)], [(7 * n + 1) * j for j in range(n)]),
        }
        for family, (x, y) in families.items():
            answer, c = run(x, y)
            sx, sy = sorted(x), sorted(y)
            assert answer == sorted((a + b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy))
            rows.append(dict(n=n, family=family, **c))
    return dict(seed=906, timings_recorded=False, counters_are_not_wall_time=True, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run the exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
