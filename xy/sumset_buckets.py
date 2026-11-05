"""CDF bucket sorting of Cartesian sums; see notes/sumset-bucket-repair.md.

Expected quadratic for independent iid Uniform[0,1] axes with unit-cost floor.
Correct for all axes in [0,1]; counted merge-sort repair is worst-case N log N.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
import argparse
import json
import random
from statistics import mean
from .sumset_projection import triangular_cdf


def merge_sort(a):
    if len(a) < 2:
        return a[:], 0
    m = len(a) // 2
    left, lc = merge_sort(a[:m])
    right, rc = merge_sort(a[m:])
    out, i, j, comparisons = [], 0, 0, lc + rc
    while i < len(left) and j < len(right):
        comparisons += 1
        if left[i] <= right[j]:
            out.append(left[i]); i += 1
        else:
            out.append(right[j]); j += 1
    return out + left[i:] + right[j:], comparisons


def bucket_sort_sums(x, y, mode="cdf"):
    n = len(x)
    if not n or len(y) != n or any(not 0 <= v <= 1 for v in x + y):
        raise ValueError('equal nonempty axes in [0,1] required')
    if mode not in ("cdf", "linear"):
        raise ValueError("unknown bucket mode")
    total = n * n
    buckets = [[] for _ in range(total)]
    for a in x:
        for b in y:
            s = a + b
            # For nonnegative inputs int is floor. This model assumption is
            # explicit, not a comparison-model operation.
            position = triangular_cdf(s) if mode == "cdf" else s / 2
            index = min(total - 1, max(0, int(total * position)))
            buckets[index].append(s)
    answer, comparisons = [], 0
    for bucket in buckets:
        ordered, count = merge_sort(bucket)
        answer.extend(ordered)
        comparisons += count
    loads = [len(b) for b in buckets]
    return answer, {'sums_generated': total, 'buckets_created': total,
                    'floor_evaluations': total,
                    'bucket_square_sum': sum(b * b for b in loads),
                    'max_bucket_size': max(loads),
                    'repair_key_comparisons': comparisons}


def verify():
    checks = 0
    for n in (1, 2, 3, 4):
        axes = list(combinations_with_replacement((Q(0), Q(1, 4), Q(1, 2), Q(1)), n))
        for x, y in product(axes, repeat=2):
            for mode in ("cdf", "linear"):
                result, counts = bucket_sort_sums(list(x), list(y), mode)
                assert result == sorted(a + b for a in x for b in y)
                assert counts['repair_key_comparisons'] <= counts['bucket_square_sum']
                checks += 1
    # Independently verify the occupancy expansion by ordered-pair enumeration.
    for n in (2, 3, 5):
        x = [Q(i, n) for i in range(n)]
        y = [Q(j, n + 1) for j in range(n)]
        _, counts = bucket_sort_sums(x, y)
        ids = [min(n*n-1, int(n*n*triangular_cdf(a+b))) for a in x for b in y]
        assert counts['bucket_square_sum'] == sum(a == b for a in ids for b in ids)
    return {'exact_cartesian_sort_checks': checks,
            'occupancy_pair_identity_checks': 3}


def experiment():
    rng = random.Random(20261105)
    rows = []
    for n in (16, 32, 64, 128):
        counters = []
        for _ in range(24):
            x, y = ([rng.random() for _ in range(n)] for _ in range(2))
            answer, c = bucket_sort_sums(x, y)
            assert answer == sorted(a+b for a in x for b in y)
            counters.append(c)
        rows.append({'n': n, 'trials': len(counters),
                     'mean_bucket_square_sum_div_n2': mean(c['bucket_square_sum'] for c in counters)/(n*n),
                     'proved_expected_square_sum_upper_bound_div_n2': (2*n*n+2*n-3)/(n*n),
                     'mean_repair_comparisons_div_n2': mean(c['repair_key_comparisons'] for c in counters)/(n*n),
                     'largest_bucket_seen': max(c['max_bucket_size'] for c in counters)})
    return {'seed': 20261105, 'arithmetic': 'floating diagnostics; Fraction verification separate',
            'input_model': 'dyadic pseudorandom proxy for continuous independent uniform samples',
            'rows': rows}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run the exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps({'verification': verify(), 'diagnostics': experiment()}, indent=2))
