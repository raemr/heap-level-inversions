"""Reproducible baseline timings; no claim of algorithmic novelty."""
import argparse
import heapq
import json
import platform
import random
import statistics
import time

from .xy_selection import heap_topk, heapify_topk, loh_topk, sorted_rows_topk, verify


def benchmark(sizes, repeats):
    rows = []
    for n in sizes:
        for family in ('uniform', 'exponential', 'clustered'):
            rng = random.Random(20261104+n)
            def draw():
                if family == 'uniform':
                    return rng.random()
                if family == 'exponential':
                    return rng.expovariate(1)
                return rng.random()+(0 if rng.random() < 0.05 else 1000)
            x, y = [draw() for _ in range(n)], [draw() for _ in range(n)]
            hx, hy = x.copy(), y.copy()
            heapq.heapify(hx)
            heapq.heapify(hy)
            for k in (16, 256, 4096):
                if k > n*n:
                    continue
                oracle, _ = sorted_rows_topk(x, y, k)
                methods = [('heap_query_only', heap_topk, hx, hy),
                           ('heapify_and_query', heapify_topk, x, y),
                           ('loh_build_and_query', loh_topk, x, y),
                           ('sort_and_row_merge', sorted_rows_topk, x, y)]
                for name, fn, a, b in methods:
                    times = []
                    for _ in range(repeats):
                        start = time.perf_counter()
                        out, info = fn(a, b, k)
                        times.append(time.perf_counter()-start)
                        assert sorted(out) == oracle
                    rows.append({'n_each': n, 'family': family, 'k': k,
                                 'method': name, 'median_seconds': statistics.median(times),
                                 **info})
    return rows


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify', action='store_true', help='include correctness verification')
    p.add_argument('--sizes', type=int, nargs='+', default=[255, 4095, 16383])
    p.add_argument('--repeats', type=int, default=3)
    args = p.parse_args()
    print(json.dumps({'python': platform.python_version(), 'platform': platform.platform(),
                      'repeats': args.repeats, 'correctness_checks': verify(),
                      'contract': 'k smallest sums, arbitrary output order; duplicates retained',
                      'preheaped_method_excludes_heap_construction': True,
                      'rows': benchmark(args.sizes, args.repeats)}, indent=2))
