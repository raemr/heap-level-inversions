"""X+Y selection baselines, correctness checks, and symmetry experiments.

Algorithms here are implementations of known ideas, not novelty claims.
LOH phases follow Serang (2021), doi:10.7717/peerj-cs.501. The product-heap
edges are his Eq. (1), credited there to Kaplan et al.; this implementation
uses an ordinary binary priority queue, not a soft heap or Frederickson's
optimal heap-selection algorithm. Quickselect is randomized expected-linear.
"""
import argparse
import heapq
import json
import random


def stats():
    return dict(pushes=0, pops=0, max_queue=0, materialized_sums=0,
                partition_visits=0, input_values_preprocessed=0)


def check_k(x, y, k):
    if not 0 <= k <= len(x)*len(y):
        raise ValueError('Require 0 <= k <= len(x)*len(y)')


def heap_topk(x, y, k, trace=False):
    """Assume x,y are ALREADY valid binary min-heaps; no linear validation."""
    check_k(x, y, k)
    info = stats()
    if not k:
        return [], info
    frontier = [(x[0]+y[0], 0, 0)]
    info['pushes'] = info['materialized_sums'] = info['max_queue'] = 1
    out = []
    for step in range(k):
        value, i, j = heapq.heappop(frontier)
        info['pops'] += 1
        out.append(value)
        if step == k-1:
            break
        children = [(i, 2*j+1), (i, 2*j+2)]
        if j == 0:
            children += [(2*i+1, 0), (2*i+2, 0)]
        for u, v in children:
            if u < len(x) and v < len(y):
                heapq.heappush(frontier, (x[u]+y[v], u, v))
                info['pushes'] += 1
                info['materialized_sums'] += 1
        info['max_queue'] = max(info['max_queue'], len(frontier))
    if trace:
        info['popped_values'] = out.copy()
    return out, info


def heapify_topk(x, y, k):
    check_k(x, y, k)
    if not k:
        return [], stats()
    x, y = list(x), list(y)
    heapq.heapify(x)
    heapq.heapify(y)
    out, info = heap_topk(x, y, k)
    info['input_values_preprocessed'] = len(x)+len(y)
    return out, info


def partition_smallest(values, k, rng, info):
    """Return k smallest and the rest, both unordered, preserving duplicates."""
    if not 0 <= k <= len(values):
        raise ValueError('invalid selection size')
    below, above = [], []
    current = list(values)
    while True:
        if k == 0:
            return below, current+above
        if k == len(current):
            return below+current, above
        pivot = current[rng.randrange(len(current))]
        low, equal, high = [], [], []
        info['partition_visits'] += len(current)
        for value in current:
            if value < pivot:
                low.append(value)
            elif value > pivot:
                high.append(value)
            else:
                equal.append(value)
        if k < len(low):
            above.extend(equal)
            above.extend(high)
            current = low
        elif k > len(low)+len(equal):
            below.extend(low)
            below.extend(equal)
            k -= len(low)+len(equal)
            current = high
        else:
            take = k-len(low)
            return below+low+equal[:take], equal[take:]+high+above


def lohify(values, rng, info):
    """Doubling layers, built by repeatedly selecting away the last layer."""
    widths = []
    remaining, width = len(values), 1
    while remaining:
        widths.append(min(width, remaining))
        remaining -= widths[-1]
        width *= 2
    work = list(values)
    info['input_values_preprocessed'] += len(work)
    layers = [None]*len(widths)
    for d in range(len(widths)-1, -1, -1):
        work, layer = partition_smallest(work, len(work)-widths[d], rng, info)
        layers[d] = (layer, min(layer), max(layer))
    return layers


def loh_query(lx, ly, k, rng=None, info=None):
    """Serang min/max layer-product exploration and final k-selection."""
    rng = rng or random.Random(0)
    info = stats() if info is None else info
    nx, ny = sum(len(t[0]) for t in lx), sum(len(t[0]) for t in ly)
    if not 0 <= k <= nx*ny:
        raise ValueError('invalid k')
    if not k:
        return [], info
    frontier, seen, candidates = [], set(), []
    def add_min(u, v):
        if u < len(lx) and v < len(ly) and (u, v) not in seen:
            seen.add((u, v))
            heapq.heappush(frontier, (lx[u][1]+ly[v][1], u, v, 0))
            info['pushes'] += 1
    add_min(0, 0)
    info['max_queue'] = 1
    covered = 0
    while covered < k:
        _, u, v, is_max = heapq.heappop(frontier)
        info['pops'] += 1
        if is_max:
            covered += len(lx[u][0])*len(ly[v][0])
        else:
            candidates.append((u, v))
            heapq.heappush(frontier, (lx[u][2]+ly[v][2], u, v, 1))
            info['pushes'] += 1
            add_min(u+1, v)
            add_min(u, v+1)
        info['max_queue'] = max(info['max_queue'], len(frontier))
    sums = [a+b for u, v in candidates for a in lx[u][0] for b in ly[v][0]]
    info['materialized_sums'] = len(sums)
    out, _ = partition_smallest(sums, k, rng, info)
    return out, info


def loh_topk(x, y, k, seed=0):
    check_k(x, y, k)
    if not k:
        return [], stats()
    rng, info = random.Random(seed), stats()
    lx, ly = lohify(x, rng, info), lohify(y, rng, info)
    return loh_query(lx, ly, k, rng, info)


def sorted_rows_topk(x, y, k):
    check_k(x, y, k)
    info = stats()
    if not k:
        return [], info
    x, y = sorted(x), sorted(y)
    info['input_values_preprocessed'] = len(x)+len(y)
    frontier, out = [(x[0]+y[0], 0, 0)], []
    info['pushes'] = info['materialized_sums'] = info['max_queue'] = 1
    for step in range(k):
        value, i, j = heapq.heappop(frontier)
        info['pops'] += 1
        out.append(value)
        if step == k-1:
            break
        children = [(i, j+1)]
        if j == 0:
            children.append((i+1, 0))
        for u, v in children:
            if u < len(x) and v < len(y):
                heapq.heappush(frontier, (x[u]+y[v], u, v))
                info['pushes'] += 1
                info['materialized_sums'] += 1
        info['max_queue'] = max(info['max_queue'], len(frontier))
    return out, info


def random_symmetry(values, rng):
    """Apply random subtree swaps to a PERFECT binary tree."""
    n = len(values)
    if n & (n+1):
        raise ValueError('requires a perfect tree')
    out = [None]*n
    def visit(source, target):
        out[target] = values[source]
        if 2*source+1 < n:
            left, right = 2*source+1, 2*source+2
            if rng.randrange(2):
                left, right = right, left
            visit(left, 2*target+1)
            visit(right, 2*target+2)
    if n:
        visit(0, 0)
    return out


def verify():
    rng = random.Random(20261104)
    cases = 0
    for nx in range(0, 10):
        for ny in range(0, 10):
            x = [rng.randrange(-5, 6) for _ in range(nx)]
            y = [rng.randrange(-5, 6) for _ in range(ny)]
            oracle = sorted(a+b for a in x for b in y)
            hx, hy = x.copy(), y.copy()
            heapq.heapify(hx)
            heapq.heapify(hy)
            for k in range(nx*ny+1):
                for fn, a, b in ((heap_topk, hx, hy), (heapify_topk, x, y),
                                  (loh_topk, x, y), (sorted_rows_topk, x, y)):
                    out, _ = fn(a, b, k)
                    assert sorted(out) == oracle[:k], (fn.__name__, nx, ny, k)
                cases += 1
    symmetry_cases = 0
    for h in range(1, 5):
        n = 2**(h+1)-1
        # Integer encoding guarantees every Cartesian sum is distinct.
        x = [v*10000 for v in rng.sample(range(1000), n)]
        y = rng.sample(range(10000), n)
        heapq.heapify(x)
        heapq.heapify(y)
        for k in (1, n, n*n//2, n*n):
            expected, old_info = heap_topk(x, y, k, trace=True)
            for _ in range(10):
                sx, sy = random_symmetry(x, rng), random_symmetry(y, rng)
                out, info = heap_topk(sx, sy, k, trace=True)
                assert out == expected and info == old_info
                symmetry_cases += 1
    return {'small_input_k_cases': cases, 'algorithms_per_case': 4,
            'symmetry_cases_with_identical_counts': symmetry_cases}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify', action='store_true')
    args = p.parse_args()
    print(json.dumps(verify() if args.verify else {'usage': 'pass --verify'}, indent=2))
