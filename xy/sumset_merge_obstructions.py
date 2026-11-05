"""Exact checks of quartic inversions in concatenated convex reference levels.

This is a lower bound on adjacent-swap repair of that specific concatenation,
not on sorting X+Y. The same family has a quadratic lattice-based algorithm.
"""
import argparse
import json
from fractions import Fraction


def family(n):
    epsilon = Fraction(1, 8)
    x = [(n - 1)*i + epsilon*i*i/(n*n) for i in range(n)]
    y = [j*j for j in range(n)]
    return x, y


def concatenation(x, y):
    n = len(x)
    levels = [[] for _ in range(2*n - 1)]
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            levels[i + j].append((a + b, i, j))
    return [entry for level in levels for entry in sorted(level)]


def count_inversions(entries):
    entries, count, width = list(entries), 0, 1
    while width < len(entries):
        out = []
        for start in range(0, len(entries), 2*width):
            middle = min(start + width, len(entries))
            end = min(start + 2*width, len(entries))
            i, j = start, middle
            while i < middle or j < end:
                if j == end or (i < middle and entries[i] <= entries[j]):
                    out.append(entries[i]); i += 1
                else:
                    out.append(entries[j]); j += 1
                    count += middle - i
        entries = out
        width *= 2
    return count, entries


def witness(n):
    assert n % 32 == 0
    m = n // 32
    x, y = family(n)
    early_max_level = (m - 1) + (30*m - 1)
    late_min_level = 16*m + 16*m
    early_min_value = x[0] + y[29*m]
    late_max_value = x[17*m - 1] + y[17*m - 1]
    assert early_max_level < late_min_level
    assert late_max_value < early_min_value
    return dict(early_rectangle_entries=m*m, late_rectangle_entries=m*m,
                forced_inverted_pairs=m**4,
                forced_live_levels=2*m - 1,
                level_separation=late_min_level - early_max_level,
                value_separation=str(early_min_value - late_max_value))


def verify():
    checks = 0
    for n in range(2, 13):
        x, y = family(n)
        # The endpoint step for Y=j^2 is n-1, and X has reference q_i=i.
        assert [int(value // (n - 1)) for value in x] == list(range(n))
        entries = concatenation(x, y)
        counted, answer = count_inversions(entries)
        brute = sum(a > b for index, a in enumerate(entries) for b in entries[index + 1:])
        assert counted == brute
        assert answer == sorted(entries)
        assert len({a for a, _, _ in entries}) == n*n
        checks += 1
    for n in (32, 64, 96, 128, 256):
        witness(n)
    return dict(independent_small_inversion_checks=checks, rectangle_witness_checks=5)


def experiment():
    from .sumset_lattice import run
    rows = []
    for n in (16, 32, 64, 128, 256):
        x, y = family(n)
        inversions, expected = count_inversions(concatenation(x, y))
        actual, c = run(x, y)
        assert c['accepted'] and actual == expected
        labels = [i + j for _, i, j in expected]
        runs = 1 + sum(a != b for a, b in zip(labels, labels[1:]))
        row = dict(n=n, output_entries=n*n, concatenation_inversions=inversions,
                   inversions_over_n4=str(Fraction(inversions, n**4)),
                   sorted_output_level_runs=runs,
                   lattice_value_comparisons=c['total_value_comparisons'],
                   lattice_digit_additions=c['digit_additions'],
                   lattice_scatter_writes=c['radix_scatter_writes'])
        if n % 32 == 0:
            row.update(witness(n))
            assert inversions >= row['forced_inverted_pairs']
        rows.append(row)
    return dict(timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
