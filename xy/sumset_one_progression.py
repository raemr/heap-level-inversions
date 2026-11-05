"""Sort an arbitrary real axis plus an arithmetic progression without real floor.

The streaming core also handles rectangular inputs and disjoint progression
pieces. It preserves decorated ties (sum, sorted-X index, sorted-Y index).
See notes/sumset-one-progression.md for the complete cost bound.
"""
import argparse
import json
import random
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement

from .sumset_runs import _sort


def counters():
    names = ('axis_comparisons axis_writes progression_checks '
             'separation_comparisons separation_subtractions separation_products '
             'clusters quotient_probes quotient_products residue_products '
             'residue_subtractions residue_comparisons residue_writes '
             'rank_writes active_initialization_writes active_search_steps '
             'active_tree_update_steps active_link_writes active_insertions '
             'active_removals active_iteration_steps levels_visited '
             'stream_entries sum_evaluations output_writes constant_streams')
    return Counter({name: 0 for name in names.split()})


class ActiveOrder:
    """A subset of known ranks: logarithmic updates, linear ordered iteration.

    A Fenwick tree locates the insertion predecessor. A doubly linked list
    makes iteration proportional to the number of active ranks, not to the
    full rank universe. All tree/index work is charged separately from keys.
    """
    def __init__(self, size, c):
        self.size, self.c = size, c
        self.tree = [0] * (size + 1)
        self.prev = [-1] * size
        self.next = [-1] * size
        self.head = -1
        self.count = 0
        self.top_bit = 1 << (size.bit_length() - 1)
        c['active_initialization_writes'] += 3 * size + 1

    def _prefix(self, rank):
        # Number of active ranks strictly less than rank.
        answer = 0
        while rank:
            self.c['active_search_steps'] += 1
            answer += self.tree[rank]
            rank -= rank & -rank
        return answer

    def _select(self, count):
        # Zero-based rank of the count-th member, with count >= 1.
        index, bit = 0, self.top_bit
        while bit:
            self.c['active_search_steps'] += 1
            candidate = index + bit
            if candidate <= self.size and self.tree[candidate] < count:
                count -= self.tree[candidate]
                index = candidate
            bit >>= 1
        return index

    def _add(self, rank, delta):
        index = rank + 1
        while index <= self.size:
            self.c['active_tree_update_steps'] += 1
            self.tree[index] += delta
            index += index & -index

    def insert(self, rank):
        before = self._prefix(rank)
        previous = self._select(before) if before else -1
        following = self.next[previous] if previous >= 0 else self.head
        self.prev[rank], self.next[rank] = previous, following
        self.c['active_link_writes'] += 2
        if previous >= 0:
            self.next[previous] = rank
        else:
            self.head = rank
        self.c['active_link_writes'] += 1
        if following >= 0:
            self.prev[following] = rank
            self.c['active_link_writes'] += 1
        self._add(rank, 1)
        self.count += 1
        self.c['active_insertions'] += 1

    def remove(self, rank):
        previous, following = self.prev[rank], self.next[rank]
        if previous >= 0:
            self.next[previous] = following
        else:
            self.head = following
        self.c['active_link_writes'] += 1
        if following >= 0:
            self.prev[following] = previous
            self.c['active_link_writes'] += 1
        self._add(rank, -1)
        self.count -= 1
        self.c['active_removals'] += 1

    def __iter__(self):
        rank = self.head
        while rank >= 0:
            self.c['active_iteration_steps'] += 1
            yield rank
            rank = self.next[rank]


def progression_step(piece, c):
    """Validate a nonempty ordered list of (value, original Y index)."""
    if not piece:
        raise ValueError('empty progression')
    if len(piece) == 1:
        return 0
    step = piece[1][0] - piece[0][0]
    c['progression_checks'] += 1
    if step < 0:
        raise ValueError('progression must be nondecreasing')
    for k in range(1, len(piece)):
        c['progression_checks'] += 1
        if piece[k][0] - piece[k - 1][0] != step:
            raise ValueError('Y piece is not an arithmetic progression')
    return step


def progression_stream(x, piece, step, c):
    """Stream sorted X + piece; X is sorted, piece is a validated progression.

    If m=len(X), L=len(piece), work is O(m L + m log(m L+1)) with
    O(m) auxiliary storage. Piece indices are increasing original Y indices.
    """
    length = len(piece)
    if step == 0:
        c['constant_streams'] += 1
        for i, value in enumerate(x):
            for other, j in piece:
                c['stream_entries'] += 1
                c['sum_evaluations'] += 1
                yield value + other, i, j
        return
    c['separation_products'] += 1
    width = length * step
    start = 0
    for end in range(1, len(x) + 1):
        if end < len(x):
            c['separation_subtractions'] += 1
            c['separation_comparisons'] += 1
            if x[end] - x[end - 1] < width:
                continue
        size, origin = end - start, x[start]
        c['clusters'] += 1
        quotients, residues = [], []
        for i in range(start, end):
            offset = x[i] - origin
            c['residue_subtractions'] += 1
            lo, hi = 0, size * length
            while lo + 1 < hi:
                mid = (lo + hi) // 2
                c['quotient_probes'] += 1
                c['quotient_products'] += 1
                if mid * step <= offset:
                    lo = mid
                else:
                    hi = mid
            quotients.append(lo)
            residues.append((offset - lo * step, i, i - start))
            c['residue_products'] += 1
            c['residue_subtractions'] += 1
        ordered = _sort(residues, c, 'residue')
        rank = [0] * size
        c['rank_writes'] += size
        for r, (_, _, local) in enumerate(ordered):
            rank[local] = r
            c['rank_writes'] += 1
        active = ActiveOrder(size, c)
        insert = remove = 0
        for level in range(quotients[-1] + length):
            c['levels_visited'] += 1
            while remove < size and quotients[remove] + length <= level:
                active.remove(rank[remove])
                remove += 1
            while insert < size and quotients[insert] <= level:
                active.insert(rank[insert])
                insert += 1
            for r in active:
                _, i, local = ordered[r]
                offset = level - quotients[local]
                value, j = piece[offset]
                c['stream_entries'] += 1
                c['sum_evaluations'] += 1
                yield x[i] + value, i, j
        start = end


def run(x, y):
    """Sort two nonempty axes, requiring sorted Y to be an exact progression."""
    if not x or not y:
        raise ValueError('nonempty axes required')
    c = counters()
    x, y = _sort(x, c, 'axis'), _sort(y, c, 'axis')
    piece = [(value, j) for j, value in enumerate(y)]
    step = progression_step(piece, c)
    answer = []
    for entry in progression_stream(x, piece, step, c):
        answer.append(entry)
        c['output_writes'] += 1
    c['total_value_comparisons'] = sum(c[k] for k in (
        'axis_comparisons', 'progression_checks', 'separation_comparisons',
        'quotient_probes', 'residue_comparisons'))
    return answer, dict(c)


def verify():
    checks, rectangular, rejected = 0, 0, 0
    alphabet = (-100, -1, Fraction(1, 3), 2, 1000000)
    for n in range(1, 7):
        for x in combinations_with_replacement(alphabet, n):
            for d in (0, Fraction(1, 7), Fraction(2, 3), 1, 3, 1000):
                for origin in (-7, Fraction(1, 5)):
                    y = [origin + d * j for j in range(n)]
                    answer, c = run(x[::-1], y[::-1])
                    assert answer == sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
                    assert c['stream_entries'] == c['output_writes'] == n * n
                    assert c['levels_visited'] <= n * n
                    assert c['active_insertions'] <= n
                    assert c['active_removals'] <= c['active_insertions']
                    checks += 1
    rng = random.Random(907)
    for m in range(1, 25):
        for length in (1, 2, 3, 7, 24):
            x = [Fraction(rng.randrange(-10**6, 10**6), rng.randrange(1, 8)) for _ in range(m)]
            d = Fraction(rng.randrange(1, 100), rng.randrange(1, 8))
            y = [Fraction(-17, 3) + j * d for j in range(length)]
            answer, c = run(x, y)
            sx = sorted(x)
            assert answer == sorted((a + b, i, j) for i, a in enumerate(sx) for j, b in enumerate(y))
            assert c['levels_visited'] <= m * length
            rectangular += 1
    for y in ([0, 1, 3], [0, 0, 1], [-5, -3, 2, 4]):
        try:
            run([0, 1, 3], y)
        except ValueError:
            rejected += 1
        else:
            raise AssertionError('accepted a non-progression')
    active_checks = 0
    for size in range(1, 65):
        c, present = counters(), set()
        active = ActiveOrder(size, c)
        for _ in range(4 * size):
            r = rng.randrange(size)
            if r in present:
                active.remove(r); present.remove(r)
            else:
                active.insert(r); present.add(r)
            assert list(active) == sorted(present)
            assert active.count == len(present)
            active_checks += 1
    return dict(exact_full_sort_checks=checks, rectangular_checks=rectangular,
                invalid_progressions_rejected=rejected, independent_active_set_checks=active_checks)


def experiment():
    rng, rows = random.Random(908), []
    for n in (16, 32, 64, 128):
        families = {
            'irregular_x': ([Fraction(rng.randrange(-n * n, n * n), 7) for _ in range(n)],
                            [Fraction(2 * j, 3) for j in range(n)]),
            'huge_separated_x': ([10**30 * i + Fraction(i * i, 3) for i in range(n)],
                                  [Fraction(j, 7) for j in range(n)]),
            'duplicates_x': ([Fraction(i % 5, 3) for i in range(n)], list(range(n))),
            'oblique_failure_now_solved': ([2 * n * i for i in range(n)],
                                           [(7 * n + 1) * j for j in range(n)]),
            'constant_y': ([i * i for i in range(n)], [3] * n),
        }
        for family, (x, y) in families.items():
            answer, c = run(x, y)
            sx, sy = sorted(x), sorted(y)
            assert answer == sorted((a + b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy))
            rows.append(dict(n=n, family=family, **c))
    return dict(seed=908, timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run the exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
