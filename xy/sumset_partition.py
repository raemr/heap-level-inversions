"""Comparison-only classification into supplied ordered threshold buckets.

Threshold construction is external and is NOT free in the algorithmic claim.
"""
from bisect import bisect_left
from itertools import combinations_with_replacement, product
import argparse
import json


def partition(x, y, thresholds):
    if any(a > b for seq in (x, y, thresholds) for a, b in zip(seq, seq[1:])):
        raise ValueError('sorted inputs required')
    buckets = [[] for _ in range(len(thresholds)+1)]
    previous = [0] * len(x)
    comparisons = 0
    for k, threshold in enumerate(thresholds):
        j = len(y)-1
        for i, a in enumerate(x):
            while j >= 0:
                comparisons += 1
                if a+y[j] <= threshold:
                    break
                j -= 1
            end = j+1
            buckets[k].extend(a+y[c] for c in range(previous[i], end))
            previous[i] = end
    for i, a in enumerate(x):
        buckets[-1].extend(a+y[c] for c in range(previous[i], len(y)))
    return buckets, {'threshold_key_comparisons': comparisons,
                     'sums_materialized': len(x)*len(y),
                     'thresholds_supplied': len(thresholds),
                     'threshold_construction_cost_included': False}


def verify():
    checks = 0
    axes = list(combinations_with_replacement((-2, 0, 3), 3))
    cuts = list(combinations_with_replacement((-2, 0, 2), 3))
    for x, y, thresholds in product(axes, axes, cuts):
        buckets, counts = partition(x, y, thresholds)
        expected = [[] for _ in buckets]
        for a in x:
            for b in y:
                expected[bisect_left(thresholds, a+b)].append(a+b)
        assert [sorted(b) for b in buckets] == [sorted(b) for b in expected]
        assert sorted(v for b in buckets for v in b) == sorted(a+b for a in x for b in y)
        assert counts['sums_materialized'] == 9
        checks += 1
    for x, y, cuts in [([], [1], []), ([1], [], [0]), ([1,2], [3], [])]:
        buckets, _ = partition(x,y,cuts)
        assert sorted(v for b in buckets for v in b) == sorted(a+b for a in x for b in y)
        checks += 1
    return {'exact_threshold_partition_checks': checks}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run the exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(verify(), indent=2))
