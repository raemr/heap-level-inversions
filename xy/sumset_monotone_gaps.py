"""Charged full sumset sorting when one sorted axis has monotone gaps.

Within reference levels, each surviving row pair crosses at most once.
A small heap merges overlapping levels. See notes/sumset-monotone-gaps.md.
The executable uses exact integers/Fractions, and never floors a real value.
"""
import argparse
import json
import random
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement

from .sumset_runs import _sort, _Heap


def _counters():
    names = ('axis_comparisons axis_writes curvature_comparisons '
             'profile_arithmetic error_range_comparisons overlap_search_comparisons '
             'separation_comparisons separation_arithmetic clusters quotient_probes '
             'quotient_products quotient_subtractions quotient_index_writes '
             'levels_visited survivor_visits active_insertions active_removals '
             'active_index_writes sum_evaluations level_key_writes '
             'repair_comparisons repair_shifts pair_shift_bound '
             'threshold_evaluations emission_boundary_comparisons '
             'heap_initial_entries heap_key_comparisons heap_slot_writes '
             'heap_pops heap_pushes peak_live_levels output_writes')
    return Counter({name: 0 for name in names.split()})


def _profile(y, c):
    n = len(y)
    gaps = [y[j + 1] - y[j] for j in range(n - 1)]
    c['profile_arithmetic'] += n - 1
    convex = concave = True
    for a, b in zip(gaps, gaps[1:]):
        c['curvature_comparisons'] += 2
        convex &= a <= b
        concave &= a >= b
    if not convex and not concave:
        raise ValueError('sorted Y must have nondecreasing or nonincreasing gaps')
    curvature = 'affine' if convex and concave else ('convex' if convex else 'concave')
    span = y[-1] - y[0]
    c['profile_arithmetic'] += 1
    if n == 1 or span == 0:
        return None, 0, 0, 1, curvature
    step = span / (n - 1)
    c['profile_arithmetic'] += 1
    errors = [v - y[0] - j * step for j, v in enumerate(y)]
    c['profile_arithmetic'] += 3 * n
    low = high = errors[0]
    for value in errors[1:]:
        c['error_range_comparisons'] += 2
        low, high = min(low, value), max(high, value)
    width = high - low
    c['profile_arithmetic'] += 1
    # Compute ceil(width/step) by bounded comparisons, not real floor.
    # Sorted Y and the endpoint step ensure width <= (n-1)*step.
    lo, hi = 0, n - 1
    while lo < hi:
        mid = (lo + hi) // 2
        c['overlap_search_comparisons'] += 1
        c['profile_arithmetic'] += 1
        if mid * step < width:
            lo = mid + 1
        else:
            hi = mid
    return step, low, width, lo + 1, curvature


def _repair(items, c):
    """Insertion sort from the previous survivor order plus newly active rows."""
    for index in range(1, len(items)):
        value, at = items[index], index
        while at:
            c['repair_comparisons'] += 1
            if items[at - 1] <= value:
                break
            items[at] = items[at - 1]
            c['repair_shifts'] += 1
            c['level_key_writes'] += 1
            at -= 1
        items[at] = value
        c['level_key_writes'] += 1


def run(x, y, exact_frontier=False):
    """Sort exact rational axes; optionally use a charged exact unseen minimum.

    Y must have monotone sorted gaps. The default retains the original uniform
    emission boundary; exact_frontier adds O(n^2) work to reduce buffering.
    """
    if not x or len(x) != len(y):
        raise ValueError('equal nonempty axes required')
    if not all(isinstance(v, (int, Fraction)) for v in list(x) + list(y)):
        raise TypeError('use integers or Fractions for exact certification')
    c = _counters()
    x = _sort([Fraction(v) for v in x], c, 'axis')
    y = _sort([Fraction(v) for v in y], c, 'axis')
    n, answer = len(x), []
    step, low_error, width, cap, curvature = _profile(y, c)
    if step is None:
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                answer.append((a + b, i, j))
                c['sum_evaluations'] += 1
                c['output_writes'] += 1
    else:
        start = 0
        separation = n * step
        c['separation_arithmetic'] += 1
        for end in range(1, n + 1):
            if end < n:
                c['separation_comparisons'] += 1
                c['separation_arithmetic'] += 1
                if x[end] - x[end - 1] < separation:
                    continue
            size, origin = end - start, x[start]
            c['clusters'] += 1
            c['pair_shift_bound'] += size * (size - 1)
            quotients = []
            for i in range(start, end):
                offset = x[i] - origin
                c['quotient_subtractions'] += 1
                lo, hi = 0, size * n
                while lo + 1 < hi:
                    mid = (lo + hi) // 2
                    c['quotient_probes'] += 1
                    c['quotient_products'] += 1
                    if mid * step <= offset:
                        lo = mid
                    else:
                        hi = mid
                quotients.append(lo)
                c['quotient_index_writes'] += 1
            active, next_row = [], 0
            heap = _Heap([], c)
            base = origin + y[0] + low_error

            def drain(threshold=None, decorated=False):
                while heap.a:
                    if threshold is not None:
                        c['emission_boundary_comparisons'] += 1
                        # A numeric lower bound retains equality. The exact
                        # frontier instead compares the full decorated key.
                        head = heap.a[0][0] if decorated else heap.a[0][0][0]
                        if head >= threshold:
                            break
                    key, entries, pos = heap.pop()
                    answer.append(key)
                    c['output_writes'] += 1
                    if pos + 1 < len(entries):
                        heap.push((entries[pos + 1], entries, pos + 1))

            for level in range(quotients[-1] + n):
                c['levels_visited'] += 1
                survivors = []
                for local in active:
                    c['survivor_visits'] += 1
                    if quotients[local] + n > level:
                        survivors.append(local)
                        c['active_index_writes'] += 1
                    else:
                        c['active_removals'] += 1
                active = survivors
                while next_row < size and quotients[next_row] <= level:
                    active.append(next_row)
                    next_row += 1
                    c['active_insertions'] += 1
                    c['active_index_writes'] += 1
                items, frontier = [], None
                for local in active:
                    i, j = start + local, level - quotients[local]
                    items.append((x[i] + y[j], i, j))
                    c['sum_evaluations'] += 1
                    c['level_key_writes'] += 1
                    if exact_frontier and j + 1 < n:
                        candidate = (x[i] + y[j + 1], i, j + 1)
                        c['frontier_sum_evaluations'] += 1
                        c['frontier_key_comparisons'] += frontier is not None
                        if frontier is None or candidate < frontier:
                            frontier = candidate
                if exact_frontier and next_row < size:
                    i = start + next_row
                    candidate = (x[i] + y[0], i, 0)
                    c['frontier_sum_evaluations'] += 1
                    c['frontier_key_comparisons'] += frontier is not None
                    if frontier is None or candidate < frontier:
                        frontier = candidate
                _repair(items, c)
                active = [key[1] - start for key in items]
                c['active_index_writes'] += len(active)
                if items:
                    heap.push((items[0], items, 0))
                    c['peak_live_levels'] = max(c['peak_live_levels'], len(heap.a))
                if exact_frontier:
                    drain(frontier, decorated=True)
                else:
                    threshold = base + (level + 1) * step
                    c['threshold_evaluations'] += 1
                    drain(threshold)
            drain()
            start = end
    c['total_value_comparisons'] = sum(c[name] for name in (
        'axis_comparisons', 'curvature_comparisons', 'error_range_comparisons',
        'overlap_search_comparisons', 'separation_comparisons', 'quotient_probes',
        'repair_comparisons', 'heap_key_comparisons', 'emission_boundary_comparisons',
        'frontier_key_comparisons'))
    return answer, dict(curvature=curvature, reference_step=None if step is None else str(step),
                        error_width=str(width), overlap_cap=cap, **c)


def _direct_repair_count(x, y):
    """Small-instance oracle using exact floor and quadratic inversion counts.

    The sorting algorithm never calls this. It independently checks the
    counted shifts, including both first-coappearance and later reversals.
    """
    n = len(x)
    if n == 1 or y[-1] == y[0]:
        return 0
    step, start, total = (y[-1] - y[0]) / (n - 1), 0, 0
    for end in range(1, n + 1):
        if end < n and x[end] - x[end - 1] < n * step:
            continue
        q = [int((v - x[start]) // step) for v in x[start:end]]
        old = []
        for level in range(q[-1] + n):
            current = [i for i in old if level < q[i - start] + n]
            current += [i for i in range(start, end) if q[i - start] == level]
            keys = [(x[i] + y[level - q[i - start]], i, level - q[i - start]) for i in current]
            total += sum(a > b for at, a in enumerate(keys) for b in keys[at + 1:])
            old = [key[1] for key in sorted(keys)]
        start = end
    return total


def verify(exact_frontier=False):
    full = replay = slope_checks = 0
    for n in range(1, 6):
        profiles = set()
        for gaps in combinations_with_replacement((0, 1, 3, 7), n - 1):
            profiles.add(gaps); profiles.add(gaps[::-1])
        for gaps in sorted(profiles):
            y = [Fraction(-3)]
            for gap in gaps:
                y.append(y[-1] + gap)
            if y[-1] != y[0]:
                step = (y[-1] - y[0]) / (n - 1)
                def ratio(d):
                    errors = [v - y[0] - j * d for j, v in enumerate(y)]
                    return (max(errors) - min(errors)) / d
                for factor in (Fraction(1, 10), Fraction(1, 2), 1, 2, 10):
                    assert ratio(step) <= ratio(step * factor)
                    slope_checks += 1
            for values in combinations_with_replacement((-7, 0, Fraction(1, 5), 1, 20), n):
                x = list(map(Fraction, values))
                answer, c = run(x[::-1], y[::-1], exact_frontier=exact_frontier)
                assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
                assert c['sum_evaluations'] == c['output_writes'] == n * n
                assert c['levels_visited'] <= n * n
                assert c['repair_shifts'] <= c['pair_shift_bound'] <= n * (n - 1)
                assert c['peak_live_levels'] <= c['overlap_cap'] <= n
                if n <= 4:
                    assert c['repair_shifts'] == _direct_repair_count(x, y)
                    replay += 1
                full += 1
    quadratic = 0
    rng = random.Random(910)
    for n in range(3, 41):
        x = [Fraction(rng.randrange(-n * n, n * n), rng.randrange(1, 8)) for _ in range(n)]
        for sign in (-1, 1):
            epsilon = Fraction(1, 8)
            y = [j + sign * epsilon * j * j / (n * n) for j in range(n)]
            answer, c = run(x, y, exact_frontier=exact_frontier)
            sx = sorted(x)
            assert answer == sorted((a + b, i, j) for i, a in enumerate(sx) for j, b in enumerate(y))
            assert c['overlap_cap'] == 2
            assert c['peak_live_levels'] <= 2
            assert c['repair_shifts'] <= n * (n - 1)
            quadratic += 1
    rejected = 0
    # Three entries have only two gaps, which are necessarily monotone.
    for n in range(4, 17):
        y = [j + Fraction((-1)**j, 8) for j in range(n)]
        try:
            run(list(range(n)), y, exact_frontier=exact_frontier)
        except ValueError:
            rejected += 1
        else:
            raise AssertionError('nonmonotone gaps accepted')
    return dict(exact_full_sort_checks=full, independent_shift_replays=replay,
                endpoint_slope_checks=slope_checks, nonperiodic_quadratic_checks=quadratic,
                nonmonotone_gap_rejections=rejected)


def experiment():
    rng, rows = random.Random(911), []
    for n in (16, 32, 64, 128):
        epsilon = Fraction(1, 8)
        dense_x = [i + epsilon * i * i / (4 * n * n) for i in range(n)]
        irregular_x = [Fraction(rng.randrange(-n * n, n * n), 13) for _ in range(n)]
        families = {
            'affine_y': (irregular_x, [Fraction(2 * j, 3) for j in range(n)]),
            'tiny_convex_nonperiodic': (dense_x, [j + epsilon * j * j / (n * n) for j in range(n)]),
            'tiny_concave_nonperiodic': (dense_x, [j - epsilon * j * j / (n * n) for j in range(n)]),
            'irregular_x_tiny_convex': (irregular_x, [j + epsilon * j * j / (n * n) for j in range(n)]),
            'broad_convex': (irregular_x, [j * j for j in range(n)]),
            'broad_concave': (irregular_x, [j * (2 * n - j) for j in range(n)]),
            'flat_then_jump': (irregular_x, [0] * (n - 1) + [n * n]),
            'constant_y': (irregular_x, [7] * n),
        }
        for family, (x, y) in families.items():
            answer, c = run(x, y)
            sx, sy = sorted(x), sorted(y)
            assert answer == sorted((a + b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy))
            assert c['repair_shifts'] <= n * (n - 1)
            assert c['peak_live_levels'] <= c['overlap_cap'] <= n
            rows.append(dict(n=n, family=family, **c))
    return dict(seed=911, timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
