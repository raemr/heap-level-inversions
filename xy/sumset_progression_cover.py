"""Full X+Y sorting adaptive to a discovered or supplied progression cover.

For n-by-n inputs and r disjoint arithmetic pieces covering sorted Y, the
charged bound is O(n^2 log(r+1)). Automatic discovery compares contiguous
pieces with a cover from the shortest period of the adjacent-gap sequence.
"""
import argparse
import json
import random
from fractions import Fraction
from itertools import combinations_with_replacement, product

from .sumset_one_progression import counters, progression_step, progression_stream
from .sumset_runs import _sort, _Heap


def gap_period(gaps, c):
    """Shortest finite-word period, using the classical prefix function."""
    if not gaps:
        return 1
    prefix = [0] * len(gaps)

    def equal(a, b):
        c['period_comparisons'] += 1
        return a == b

    for i in range(1, len(gaps)):
        matched = prefix[i - 1]
        while matched and not equal(gaps[i], gaps[matched]):
            matched = prefix[matched - 1]
        if equal(gaps[i], gaps[matched]):
            matched += 1
        prefix[i] = matched
        c['period_index_writes'] += 1
    return len(gaps) - prefix[-1]


def contiguous_cover(y, gaps, c):
    pieces, start = [], 0
    while start < len(y):
        end = min(start + 2, len(y))
        while end < len(y):
            c['contiguous_comparisons'] += 1
            if gaps[end - 1] != gaps[start]:
                break
            end += 1
        pieces.append(list(range(start, end)))
        c['cover_index_writes'] += end - start
        start = end
    return pieces


def discover_cover(y, c, mode='auto'):
    if mode not in ('auto', 'contiguous', 'periodic'):
        raise ValueError('unknown cover mode')
    gaps = [y[j + 1] - y[j] for j in range(len(y) - 1)]
    c['gap_subtractions'] += len(gaps)
    contiguous = contiguous_cover(y, gaps, c)
    period = gap_period(gaps, c)
    periodic = [list(range(j, len(y), period)) for j in range(period)]
    c['cover_index_writes'] += len(y)
    if mode == 'contiguous' or (mode == 'auto' and len(contiguous) <= len(periodic)):
        answer, source = contiguous, 'contiguous'
    else:
        answer, source = periodic, 'periodic_gaps'
    return answer, dict(cover_source=source, contiguous_pieces=len(contiguous), gap_period=period)


def validate_cover(y, cover, c):
    seen = [False] * len(y)
    pieces, steps = [], []
    for indices in cover:
        if not indices:
            raise ValueError('empty cover piece')
        previous = -1
        piece = []
        for j in indices:
            c['index_cover_checks'] += 1
            if not isinstance(j, int) or j <= previous or j < 0 or j >= len(y) or seen[j]:
                raise ValueError('cover indices must be disjoint and increasing')
            seen[j] = True
            piece.append((y[j], j))
            previous = j
        pieces.append(piece)
        steps.append(progression_step(piece, c))
    if not all(seen):
        raise ValueError('cover omits Y entries')
    return pieces, steps


def run(x, y, mode='auto', cover=None):
    """Sort full labeled sums. A supplied cover uses indices of sorted Y."""
    if not x or not y:
        raise ValueError('nonempty axes required')
    c = counters()
    extra = ('gap_subtractions period_comparisons period_index_writes '
             'contiguous_comparisons cover_index_writes index_cover_checks '
             'heap_initial_entries heap_key_comparisons heap_slot_writes '
             'heap_pops heap_pushes')
    c.update({name: 0 for name in extra.split()})
    x, y = _sort(x, c, 'axis'), _sort(y, c, 'axis')
    if cover is None:
        cover, metadata = discover_cover(y, c, mode)
    else:
        metadata = dict(cover_source='supplied', contiguous_pieces=None, gap_period=None)
    pieces, steps = validate_cover(y, cover, c)
    streams = [iter(progression_stream(x, piece, step, c)) for piece, step in zip(pieces, steps)]
    out = []
    if len(streams) == 1:
        for entry in streams[0]:
            out.append(entry)
            c['output_writes'] += 1
    else:
        heap = _Heap(((next(stream), s, 0) for s, stream in enumerate(streams)), c)
        while heap.a:
            key, s, _ = heap.pop()
            out.append(key)
            c['output_writes'] += 1
            entry = next(streams[s], None)
            if entry is not None:
                heap.push((entry, s, 0))
    c['total_value_comparisons'] = sum(c[k] for k in (
        'axis_comparisons', 'progression_checks', 'separation_comparisons',
        'quotient_probes', 'residue_comparisons', 'period_comparisons',
        'contiguous_comparisons', 'heap_key_comparisons'))
    return out, dict(**metadata, progressions=len(pieces),
                     piece_lengths=[len(piece) for piece in pieces], **c)


def _minimum_contiguous_pieces(y):
    """Independent exhaustive-interval dynamic program for small test inputs."""
    best = [0] + [len(y)] * len(y)
    for end in range(1, len(y) + 1):
        for start in range(end):
            segment = y[start:end]
            if len(segment) < 3 or all(segment[k] - segment[k - 1] == segment[1] - segment[0]
                                       for k in range(2, len(segment))):
                best[end] = min(best[end], best[start] + 1)
    return best[-1]


def verify():
    structures = sorts = 0
    for n in range(1, 8):
        for gaps in product((0, 1, 3), repeat=n - 1):
            y = [-7]
            for gap in gaps:
                y.append(y[-1] + gap)
            expected_period = next((p for p in range(1, len(gaps) + 1)
                                    if all(gaps[k] == gaps[k - p] for k in range(p, len(gaps)))), 1)
            c = counters()
            for mode in ('auto', 'contiguous', 'periodic'):
                cover, metadata = discover_cover(y, c, mode)
                validate_cover(y, cover, c)
                assert metadata['gap_period'] == expected_period
                assert metadata['contiguous_pieces'] == _minimum_contiguous_pieces(y)
            structures += 1
            if n <= 5:
                for x in combinations_with_replacement((-3, 0, 2), n):
                    expected = sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
                    for mode in ('auto', 'contiguous', 'periodic'):
                        answer, cc = run(x[::-1], y[::-1], mode)
                        assert answer == expected
                        assert cc['stream_entries'] == cc['output_writes'] == n * n
                        assert cc['levels_visited'] <= n * n
                        assert cc['active_insertions'] <= n * cc['progressions']
                        sorts += 1
    supplied = 0
    for n in range(2, 17):
        y = [j * j for j in range(n)]
        x = [Fraction(i, 7) for i in range(n)]
        # Singleton pieces always form a valid supplied cover; do not rely
        # on an unimplemented optimal-progression-cover oracle.
        answer, c = run(x, y, cover=[[j] for j in range(n)])
        assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
        assert c['progressions'] == n
        supplied += 1
    rejected = 0
    for cover in ([[0], [0, 1, 2]], [[0, 1]], [[2, 1], [0]], [[0, 1, 3]], [[0, 1, 2]]):
        try:
            run([0, 1, 2], [0, 1, 3], cover=cover)
        except ValueError:
            rejected += 1
        else:
            raise AssertionError('invalid cover accepted')
    return dict(independent_cover_structure_checks=structures, exact_full_sort_checks=sorts,
                supplied_cover_checks=supplied, invalid_covers_rejected=rejected)


def experiment():
    rng, rows = random.Random(909), []
    for n in (16, 32, 64, 128):
        x = [Fraction(i * i, 7) for i in range(n)]
        eps = Fraction(1, 1000)
        alternating_x = [Fraction(i) + eps * i * i / (4 * n * n) for i in range(n)]
        families = {
            'one_progression': (x, [Fraction(2 * j, 3) for j in range(n)]),
            'tiny_alternating_error': (alternating_x, [j + eps * (-1)**j for j in range(n)]),
            'three_period_gaps': (x, [3 * (j // 3) + (0, Fraction(1, 2), Fraction(5, 4))[j % 3]
                                      for j in range(n)]),
            'two_contiguous_pieces': (x, [j if j < n // 2 else 2 * j for j in range(n)]),
            'tiny_quadratic_error': (x, [j + eps * j * j / (n * n) for j in range(n)]),
            'irregular_integer': ([rng.randrange(10**8) for _ in range(n)],
                                  [rng.randrange(10**8) for _ in range(n)]),
            'quadratic_axis': (x, [j * j for j in range(n)]),
        }
        for family, (a, b) in families.items():
            answer, c = run(a, b)
            sa, sb = sorted(a), sorted(b)
            assert answer == sorted((u + v, i, j) for i, u in enumerate(sa) for j, v in enumerate(sb))
            rows.append(dict(n=n, family=family, **c))
    return dict(seed=909, timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run the exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
