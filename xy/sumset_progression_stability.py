"""Margin certificates and exact cubic reversals under tiny AP perturbations.

The reversal obstruction concerns pairwise/adjacent-swap maintenance, not
general sorting. The alternating family has a two-progression cover.
"""
import argparse
import json
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product

from .sumset_one_progression import counters, progression_stream
from .sumset_progression_cover import run as cover_sort
from .sumset_runs import _sort


def _margin(x, length, step, c):
    """Minimum circular residue spacing over separated clusters; no floor."""
    margin, start = step, 0
    for end in range(1, len(x) + 1):
        if end < len(x):
            c['margin_separation_tests'] += 1
            if x[end] - x[end - 1] < length * step:
                continue
        size, origin = end - start, x[start]
        residues = []
        for i in range(start, end):
            offset = x[i] - origin
            lo, hi = 0, size * length
            while lo + 1 < hi:
                mid = (lo + hi) // 2
                c['margin_quotient_probes'] += 1
                if mid * step <= offset:
                    lo = mid
                else:
                    hi = mid
            residues.append(offset - lo * step)
        residues = _sort(residues, c, 'margin_residue')
        for a, b in zip(residues, residues[1:]):
            margin = min(margin, b - a)
            c['margin_spacing_tests'] += 1
        margin = min(margin, step + residues[0] - residues[-1])
        c['margin_spacing_tests'] += 1
        start = end
    return margin


def certified_sort(x, y, step):
    """Return a sorted answer if the supplied-step margin certifies it, else None.

    Certificate discovery is O(n log n), accepted sorting O(n^2) for equal
    lengths. Rejection is not a claim that no other certificate would work.
    """
    if not x or not y or step <= 0:
        raise ValueError('nonempty axes and a positive reference step required')
    c = counters()
    x, y = _sort(x, c, 'axis'), _sort(y, c, 'axis')
    errors = [value - y[0] - j * step for j, value in enumerate(y)]
    c['error_arithmetic_operations'] = 3 * len(y)
    c['error_range_comparisons'] = 2 * (len(y) - 1)
    error_width = max(errors) - min(errors)
    margin = _margin(x, len(y), step, c)
    c['margin_acceptance_tests'] += 1
    accepted = error_width < margin
    result = None
    if accepted:
        virtual_piece = [(y[0] + j * step, j) for j in range(len(y))]
        result = []
        for _, i, j in progression_stream(x, virtual_piece, step, c):
            result.append((x[i] + y[j], i, j))
            c['sum_evaluations'] += 1
            c['output_writes'] += 1
    return result, dict(accepted=accepted, margin=str(margin),
                        error_width=str(error_width), **c)


def alternating_family(n, epsilon):
    x = [i + epsilon * i * i / (4 * n * n) for i in range(n)]
    y = [j + epsilon * (-1)**j for j in range(n)]
    return x, y


def _inversions(values):
    """Independent merge-count of inversions in a sequence of distinct ranks."""
    if len(values) < 2:
        return values, 0
    mid = len(values) // 2
    a, left = _inversions(values[:mid])
    b, right = _inversions(values[mid:])
    i = j = 0
    answer, total = [], left + right
    while i < len(a) and j < len(b):
        if a[i] < b[j]:
            answer.append(a[i]); i += 1
        else:
            answer.append(b[j]); j += 1
            total += len(a) - i
    return answer + a[i:] + b[j:], total


def measured_reversals(x, y):
    """Measure survivor-order changes directly from exact sum comparisons."""
    n, previous, total = len(x), [], 0
    for level in range(2 * n - 1):
        current = [i for _, i in sorted((x[i] + y[level - i], i)
                                        for i in range(max(0, level - n + 1), min(n - 1, level) + 1))]
        position = {i: rank for rank, i in enumerate(current)}
        survivors = [position[i] for i in previous if i in position]
        total += _inversions(survivors)[1]
        previous = current
    return total


def reversal_formula(n):
    return (2 * n**3 - 3 * n**2 - 2 * n + 3 * (n % 2)) // 12


def no_three_term_family(n, epsilon):
    return [j + epsilon * j * j / (n * n) for j in range(n)]


def verify():
    trials = accepted = 0
    for n in range(1, 5):
        for x in combinations_with_replacement((0, Fraction(1, 4), Fraction(3, 4), 3), n):
            for errors in product((Fraction(-1, 64), 0, Fraction(1, 64)), repeat=n):
                y = [j + errors[j] for j in range(n)]
                answer, c = certified_sort(x, y, Fraction(1))
                if c['accepted']:
                    assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
                    assert c['output_writes'] == n * n
                    accepted += 1
                else:
                    assert answer is None
                trials += 1
    positive = 0
    for n in range(2, 41):
        d = Fraction(3, 7)
        x = [d * (i + Fraction(i * i, 4 * n * n)) for i in range(n)]
        epsilon = d / (100 * n * n)
        y = [d * j + epsilon * (-1)**j for j in range(n)]
        answer, c = certified_sort(x[::-1], y[::-1], d)
        assert c['accepted']
        assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
        positive += 1
    negative = 0
    for n in range(3, 33):
        for epsilon in (Fraction(1, 8), Fraction(1, 10**12)):
            x, y = alternating_family(n, epsilon)
            answer, c = certified_sort(x, y, Fraction(1))
            assert answer is None and not c['accepted']
            assert measured_reversals(x, y) == reversal_formula(n)
            assert reversal_formula(n) == sum((n - gap) * (n - gap - 1) for gap in range(1, n, 2))
            exact, cc = cover_sort(x, y)
            assert exact == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
            assert len({p[0] for p in exact}) == n * n
            assert cc['progressions'] == 2
            negative += 1
    exact_cover_obstructions = 0
    for n in range(3, 33):
        for epsilon in (Fraction(1, 8), Fraction(1, 10**12)):
            y = no_three_term_family(n, epsilon)
            assert all(a + c != 2 * b for a, b, c in combinations(y, 3))
            x = [Fraction(i * i, 7) for i in range(n)]
            answer, c = cover_sort(x, y)
            assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
            assert c['progressions'] == (n + 1) // 2
            assert c['gap_period'] == n - 1
            exact_cover_obstructions += 1
    return dict(exhaustive_margin_trials=trials, accepted_exact_orders=accepted,
                nonuniform_positive_margin_checks=positive,
                exact_cubic_reversal_and_two_piece_checks=negative,
                no_three_term_progression_checks=exact_cover_obstructions)


def experiment():
    rows = []
    for n in (16, 32, 64, 128):
        for epsilon in (Fraction(1, 8), Fraction(1, 10**12)):
            x, y = alternating_family(n, epsilon)
            count = measured_reversals(x, y)
            assert count == reversal_formula(n)
            answer, c = cover_sort(x, y)
            assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
            rows.append(dict(n=n, epsilon=str(epsilon), pair_reversals=count,
                             outputs=n * n, cover_pieces=c['progressions'],
                             cover_source=c['cover_source'],
                             cover_value_comparisons=c['total_value_comparisons'],
                             cover_heap_slot_writes=c['heap_slot_writes']))
    return dict(timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run the exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
