"""Charged run merging and inexpensive antidiagonal certificates for X+Y.

Exact numeric inputs, equal nonempty axes, decorated ties (sum, row, column).
No value-floor, sorted-output oracle, or input-distribution assumption.
See notes/sumset-run-certificates.md for guarantees and counterexamples.
"""
import argparse
import json
import random
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product


def _sort(values, c, stage):
    """Bottom-up merge sort; count key decisions and writes, including copies."""
    a = list(values)
    c[stage + '_writes'] += len(a)
    width = 1
    while width < len(a):
        out = []
        for start in range(0, len(a), 2 * width):
            mid = min(start + width, len(a))
            end = min(start + 2 * width, len(a))
            i, j = start, mid
            while i < mid or j < end:
                if i < mid and j < end:
                    c[stage + '_comparisons'] += 1
                    left = a[i] <= a[j]
                else:
                    left = i < mid
                if left:
                    out.append(a[i]); i += 1
                else:
                    out.append(a[j]); j += 1
                c[stage + '_writes'] += 1
        a = out
        width *= 2
    return a


class _Heap:
    """Binary heap of (decorated key, sequence index, position)."""
    def __init__(self, entries, c):
        self.a = list(entries)
        self.c = c
        c['heap_slot_writes'] += len(self.a)
        c['heap_initial_entries'] += len(self.a)
        for i in range(len(self.a) // 2 - 1, -1, -1):
            self._down(i)

    def _less(self, i, j):
        self.c['heap_key_comparisons'] += 1
        return self.a[i][0] < self.a[j][0]

    def _swap(self, i, j):
        self.a[i], self.a[j] = self.a[j], self.a[i]
        self.c['heap_slot_writes'] += 2

    def _down(self, i):
        while 2 * i + 1 < len(self.a):
            j = 2 * i + 1
            if j + 1 < len(self.a) and self._less(j + 1, j):
                j += 1
            if not self._less(j, i):
                break
            self._swap(i, j)
            i = j

    def pop(self):
        self.c['heap_pops'] += 1
        answer = self.a[0]
        last = self.a.pop()
        if self.a:
            self.a[0] = last
            self.c['heap_slot_writes'] += 1
            self._down(0)
        return answer

    def push(self, value):
        self.c['heap_pushes'] += 1
        self.a.append(value)
        self.c['heap_slot_writes'] += 1
        i = len(self.a) - 1
        while i:
            parent = (i - 1) // 2
            if not self._less(i, parent):
                break
            self._swap(i, parent)
            i = parent


def _prefix_end(key_at, pos, length, competitor, c):
    """First key >= competitor, knowing key_at(pos) < competitor.

    Galloping brackets only the winning prefix, then binary-searches it.
    Costs O(1 + log(winning length + 1)), even if the rest is much longer.
    """
    lo, step = pos + 1, 1
    while pos + step < length:
        probe = pos + step
        c['gallop_key_comparisons'] += 1
        if key_at(probe) >= competitor:
            hi = probe
            break
        lo = probe + 1
        step *= 2
    else:
        hi = length
    while lo < hi:
        mid = (lo + hi) // 2
        c['gallop_key_comparisons'] += 1
        if key_at(mid) < competitor:
            lo = mid + 1
        else:
            hi = mid
    return lo


def _merge_sequences(sequences, key, c, out):
    # Descriptor = (first row, first column, row step, column step, length).
    # Every sequence is already certified increasing in decorated order.
    def at(s, k):
        i, j, di, dj, _ = sequences[s]
        return key(i + k * di, j + k * dj)

    heap = _Heap(((at(s, 0), s, 0) for s in range(len(sequences))), c)
    while heap.a:
        head, s, pos = heap.pop()
        length = sequences[s][4]
        end = (_prefix_end(lambda k: at(s, k), pos, length,
                           heap.a[0][0], c) if heap.a else length)
        c['run_batches'] += 1
        c['largest_batch'] = max(c['largest_batch'], end - pos)
        out.append(head)
        c['output_writes'] += 1
        for k in range(pos + 1, end):
            out.append(at(s, k))
            c['output_writes'] += 1
        if end < length:
            heap.push((at(s, end), s, end))


def _diagonals(x, y, key, c):
    """Return certified sorted antidiagonals and whether they concatenate.

    Increasing row orientation permits equal gaps (ties increase row index).
    Decreasing row orientation requires strict gap separation.
    """
    n = len(x)
    if n == 1:
        c['sequence_descriptors'] += 1
        return [(0, 0, 1, -1, 1)], True
    bounds = []
    for axis in (x, y):
        low = high = axis[1] - axis[0]
        c['gap_subtractions'] += 1
        for i in range(2, n):
            gap = axis[i] - axis[i - 1]
            c['gap_subtractions'] += 1
            c['gap_order_comparisons'] += 2
            low, high = min(low, gap), max(high, gap)
        bounds.append((low, high))
    c['gap_order_comparisons'] += 1
    if bounds[0][0] >= bounds[1][1]:
        direction = 1
    else:
        c['gap_order_comparisons'] += 1
        if bounds[0][1] < bounds[1][0]:
            direction = -1
        else:
            return None, False
    sequences = []
    previous_max = None
    separated = True
    for d in range(2 * n - 1):
        low, high = max(0, d - n + 1), min(n - 1, d)
        i = low if direction == 1 else high
        last = high if direction == 1 else low
        first_key, last_key = key(i, d - i), key(last, d - last)
        if previous_max is not None:
            c['diagonal_boundary_comparisons'] += 1
            if previous_max >= first_key:
                separated = False
        previous_max = last_key
        sequences.append((i, d - i, direction, -direction, high - low + 1))
        c['sequence_descriptors'] += 1
    return sequences, separated


def _separated_axis(n, columns, key, c):
    """Certify disjoint consecutive row or column ranges in O(n) work."""
    sequences = []
    previous_max = None
    for s in range(n):
        i, j, di, dj = (0, s, 1, 0) if columns else (s, 0, 0, 1)
        first, last = key(i, j), key(i + (n - 1) * di, j + (n - 1) * dj)
        if previous_max is not None:
            c['axis_boundary_comparisons'] += 1
            if previous_max >= first:
                return None
        previous_max = last
        sequences.append((i, j, di, dj, n))
        c['sequence_descriptors'] += 1
    return sequences


def run(x, y, mode='certified', seed=0):
    """Sort all decorated Cartesian sums and return operation counters.

    Modes: rows (global galloping merge), sampled_rows (own sampled buckets),
    certified (O(n) row/column/diagonal certificates, with merging fallback).
    Values must have an exact total order; floating-point NaNs are unsupported.
    """
    n = len(x)
    if not n or len(y) != n:
        raise ValueError('equal nonempty axes required')
    if mode not in ('rows', 'sampled_rows', 'certified'):
        raise ValueError('unknown mode')
    names = ('axis_comparisons axis_writes threshold_comparisons threshold_writes '
             'sample_index_draws classification_comparisons classification_row_visits '
             'sequence_descriptors gap_subtractions gap_order_comparisons '
             'axis_boundary_comparisons diagonal_boundary_comparisons '
             'heap_initial_entries heap_key_comparisons '
             'heap_slot_writes heap_pops heap_pushes gallop_key_comparisons '
             'run_batches largest_batch sum_evaluations output_writes')
    c = Counter({name: 0 for name in names.split()})
    x, y = _sort(x, c, 'axis'), _sort(y, c, 'axis')

    def key(i, j):
        c['sum_evaluations'] += 1
        return x[i] + y[j], i, j

    out = []
    path = mode
    if mode == 'certified':
        sequences = _separated_axis(n, False, key, c)
        separated, concatenation_path = sequences is not None, 'row_concatenation'
        if sequences is None:
            sequences = _separated_axis(n, True, key, c)
            separated, concatenation_path = sequences is not None, 'column_concatenation'
        if sequences is None:
            sequences, separated = _diagonals(x, y, key, c)
            concatenation_path = 'antidiagonal_concatenation'
        if sequences is not None:
            if separated:
                path = concatenation_path
                for i, j, di, dj, length in sequences:
                    c['run_batches'] += 1
                    c['largest_batch'] = max(c['largest_batch'], length)
                    for k in range(length):
                        out.append(key(i + k * di, j + k * dj))
                        c['output_writes'] += 1
            else:
                path = 'antidiagonal_merge'
                _merge_sequences(sequences, key, c, out)
        else:
            path = 'row_merge_fallback'
            sequences = [(i, 0, 0, 1, n) for i in range(n)]
            c['sequence_descriptors'] += n
            _merge_sequences(sequences, key, c, out)
    elif mode == 'rows':
        sequences = [(i, 0, 0, 1, n) for i in range(n)]
        c['sequence_descriptors'] += n
        _merge_sequences(sequences, key, c, out)
    else:
        rng = random.Random(seed)
        thresholds = []
        for _ in range(n):
            thresholds.append(key(rng.randrange(n), rng.randrange(n)))
            c['sample_index_draws'] += 2
        thresholds = _sort(thresholds, c, 'threshold')
        previous = [0] * n
        for threshold in thresholds:
            j, sequences = n - 1, []
            for i in range(n):
                c['classification_row_visits'] += 1
                while j >= 0:
                    c['classification_comparisons'] += 1
                    if key(i, j) <= threshold:
                        break
                    j -= 1
                end = j + 1
                if end > previous[i]:
                    sequences.append((i, previous[i], 0, 1, end - previous[i]))
                    c['sequence_descriptors'] += 1
                previous[i] = end
            _merge_sequences(sequences, key, c, out)
        sequences = []
        for i, start in enumerate(previous):
            c['classification_row_visits'] += 1
            if start < n:
                sequences.append((i, start, 0, 1, n - start))
                c['sequence_descriptors'] += 1
        _merge_sequences(sequences, key, c, out)
    c['total_key_comparisons'] = sum(c[name] for name in (
        'axis_comparisons', 'threshold_comparisons', 'classification_comparisons',
        'axis_boundary_comparisons', 'diagonal_boundary_comparisons', 'heap_key_comparisons',
        'gallop_key_comparisons'))
    return out, dict(path=path, **c)


def label_runs(answer, label):
    """Offline diagnostic only; never consulted by the sorting algorithm."""
    return sum(k == 0 or label(answer[k - 1]) != label(p)
               for k, p in enumerate(answer))


def verify():
    checks, certificates = 0, Counter()
    for n in range(1, 5):
        axes = list(combinations_with_replacement((-2, 0, 1, 2, 3), n))
        for x, y in product(axes, repeat=2):
            expected = sorted((a + b, i, j)
                              for i, a in enumerate(x) for j, b in enumerate(y))
            rho = label_runs(expected, lambda p: p[1])
            for mode, seed in (('rows', 0), ('sampled_rows', 0),
                               ('sampled_rows', 7), ('certified', 0)):
                answer, c = run(x[::-1], y[::-1], mode, seed)
                assert answer == expected
                assert c['output_writes'] == n * n
                if mode == 'rows':
                    assert c['run_batches'] == rho
                if mode == 'sampled_rows':
                    assert c['run_batches'] <= rho + n
                    assert c['classification_comparisons'] <= 2 * n * n
                if mode == 'certified':
                    certificates[c['path']] += 1
                    if c['path'] == 'antidiagonal_merge':
                        assert c['run_batches'] == label_runs(expected, lambda p: p[1] + p[2])
                checks += 1
    # Independent exact rational checks of the exponential-search boundary.
    prefix_checks = 0
    for length in range(1, 65):
        for pos in range(length):
            for end in {pos + 1, min(pos + 2, length), (pos + length + 1) // 2, length}:
                c = Counter()
                found = _prefix_end(lambda k: Fraction(k), pos, length,
                                    Fraction(2 * end - 1, 2), c)
                assert found == end
                assert c['gallop_key_comparisons'] <= 2 * (end - pos).bit_length() + 1
                prefix_checks += 1
    obstruction_checks, rational_checks = 0, 0
    for n in range(2, 41):
        x, y = [(n + 1) * i for i in range(n)], [n * j for j in range(n)]
        answer, c = run(x, y)
        expected = sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
        assert answer == expected
        assert len({p[0] for p in answer}) == n * n
        assert label_runs(answer, lambda p: p[1]) == n * n - 2
        assert label_runs(answer, lambda p: p[2]) == n * n
        assert c['path'] == ('row_concatenation' if n == 2 else 'antidiagonal_concatenation')
        assert c['run_batches'] == (n if n == 2 else 2 * n - 1)
        obstruction_checks += 1
        # Non-AP perturbations preserve the certificate, in either orientation.
        x = [(n + 1) * i + Fraction(i % 2, 10 * n) for i in range(n)]
        y = [n * j + Fraction(j % 3, 20 * n) for j in range(n)]
        for a, b in ((x, y), (y, x)):
            answer, c = run(a, b)
            assert answer == sorted((v + w, i, j) for i, v in enumerate(a) for j, w in enumerate(b))
            assert c['path'].endswith('_concatenation')
            rational_checks += 1
    palette_checks = 0
    for n in range(5, 41):
        x, y = [n * i for i in range(n)], [(3 * n + 1) * j for j in range(n)]
        answer, c = run(x, y)
        assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
        assert len({p[0] for p in answer}) == n * n
        assert c['path'] == 'antidiagonal_merge'
        for label in (lambda p: p[1], lambda p: p[2], lambda p: p[1] + p[2]):
            assert label_runs(answer, label) >= n * n - 4 * n + 4
        palette_checks += 1
    general_palette_checks = 0
    for q in range(2, 7):
        palette = [(1, k) for k in range(8) if k != q] + [(0, 1)]
        for n in range(q + 2, 21):
            x, y = [n * i for i in range(n)], [(q * n + 1) * j for j in range(n)]
            answer, _ = run(x, y)
            assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
            # Even choosing a different allowed direction for each batch
            # cannot cross an adjacent pair whose labels all differ.
            forced = sum(all(a * u[1] + b * u[2] != a * v[1] + b * v[2]
                             for a, b in palette)
                         for u, v in zip(answer, answer[1:]))
            assert 1 + forced >= n * n - (q + 1) * (n - 1)
            general_palette_checks += 1
    assert all(certificates[p] for p in ('row_concatenation', 'column_concatenation',
                                        'antidiagonal_concatenation',
                                        'antidiagonal_merge', 'row_merge_fallback'))
    return dict(exact_sort_checks=checks, search_boundary_checks=prefix_checks,
                distinct_sum_obstruction_checks=obstruction_checks,
                non_ap_rational_certificate_checks=rational_checks,
                three_direction_obstruction_checks=palette_checks,
                finite_direction_palette_checks=general_palette_checks,
                certificate_paths=dict(certificates))


def experiment():
    rng, rows = random.Random(905), []
    for n in (16, 32, 64, 128):
        families = {
            'uniform_integer': ([rng.randrange(10**8) for _ in range(n)],
                                [rng.randrange(10**8) for _ in range(n)]),
            'row_separated': ([n * i for i in range(n)], list(range(n))),
            'column_separated': (list(range(n)), [n * j for j in range(n)]),
            'distinct_antidiagonal': ([(n + 1) * i for i in range(n)], [n * j for j in range(n)]),
            'overlapping_diagonals': (list(range(n)), [3 * j for j in range(n)]),
            'slope_three_distinct': ([n * i for i in range(n)], [(3 * n + 1) * j for j in range(n)]),
            'clustered': ([100000 * (i % 2) + rng.randrange(100) for i in range(n)],
                          [100000 * (i % 3) + rng.randrange(100) for i in range(n)]),
        }
        for family, (x, y) in families.items():
            sx, sy = sorted(x), sorted(y)
            expected = sorted((a + b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy))
            labels = dict(row_runs=label_runs(expected, lambda p: p[1]),
                          column_runs=label_runs(expected, lambda p: p[2]),
                          diagonal_runs=label_runs(expected, lambda p: p[1] + p[2]))
            for mode in ('rows', 'sampled_rows', 'certified'):
                answer, c = run(x, y, mode, seed=n)
                assert answer == expected
                rows.append(dict(n=n, family=family, mode=mode, **labels, **c))
    return dict(seed=905, timings_recorded=False, counters_are_not_wall_time=True, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run the exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
