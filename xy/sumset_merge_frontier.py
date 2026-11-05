"""Verify a charged exact frontier for the monotone-gap level merger.

This improves premature buffering, without eliminating genuine level overlap.
The baseline entry point retains its original default and reproducible output.
"""
import argparse
import json
import random
from fractions import Fraction

from .sumset_monotone_gaps import run, verify


def experiment():
    rng, rows = random.Random(1814), []
    for n in (16, 32, 64, 128):
        y = [j*j for j in range(n)]
        families = {
            'column_separated': ([Fraction(rng.randrange(1000), 2000) for _ in range(n)], y),
            'dense_quartic_obstruction': ([(n-1)*i + Fraction(i*i, 8*n*n) for i in range(n)], y),
            'irregular_x_broad_convex': ([Fraction(rng.randrange(-n*n, n*n), 13) for _ in range(n)], y),
            'flat_then_jump': ([Fraction(i // 3) for i in range(n)], [0]*(n-1) + [n*n]),
        }
        for family, (x, y) in families.items():
            original, bc = run(x, y)
            actual, c = run(x, y, exact_frontier=True)
            sx, sy = sorted(x), sorted(y)
            expected = sorted((a+b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy))
            assert original == actual == expected
            assert c['peak_live_levels'] <= bc['peak_live_levels'] <= c['overlap_cap']
            assert c.get('frontier_sum_evaluations', 0) <= 2*n*n
            if family == 'column_separated':
                assert c['peak_live_levels'] == 1
            if family == 'dense_quartic_obstruction' and n % 32 == 0:
                assert c['peak_live_levels'] >= n // 16 - 1
            rows.append(dict(n=n, family=family, overlap_cap=c['overlap_cap'],
                             baseline_peak=bc['peak_live_levels'], exact_peak=c['peak_live_levels'],
                             baseline_value_comparisons=bc['total_value_comparisons'],
                             exact_value_comparisons=c['total_value_comparisons'],
                             additional_sum_evaluations=c.get('frontier_sum_evaluations', 0),
                             additional_key_comparisons=c.get('frontier_key_comparisons', 0),
                             exact_heap_comparisons=c['heap_key_comparisons'],
                             baseline_heap_comparisons=bc['heap_key_comparisons']))
    return dict(seed=1814, timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(exact_frontier=True), diagnostics=experiment()), indent=2))
