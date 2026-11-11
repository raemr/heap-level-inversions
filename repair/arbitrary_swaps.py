"""Exact arbitrary-swap repair of heap levels. Python 3.10+, standard library.

Run: python3 arbitrary_swaps.py --max-height 5 --output repair/results/arbitrary-swaps.json
No heap condition is imposed on intermediate swap states.
"""
import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json
from math import factorial, sqrt


def depths(n):
    return tuple((i + 1).bit_length() - 1 for i in range(n))


def is_heap(a):
    return all(a[(i - 1) // 2] < a[i] for i in range(1, len(a)))


def depth_word(a):
    d = depths(len(a))
    return tuple(d[i] for i in sorted(range(len(a)), key=a.__getitem__))


def inv(w):
    return sum(x > y for i, x in enumerate(w) for y in w[i + 1:])


def matrix(w):
    target = tuple(sorted(w))
    k = max(w) + 1
    flat = [0] * (k * k)
    for current, needed in zip(w, target):
        flat[current * k + needed] += 1
    return tuple(flat)


@lru_cache(None)
def cycle_max(k, flat):
    """Max number of simple directed cycles partitioning off-diagonal edges.

    Choose one edge, enumerate every simple directed cycle containing it,
    remove that cycle and recurse. Every Eulerian graph admits a decomposition,
    and every optimum can be made simple (splitting a nonsimple cycle helps).
    """
    try:
        edge = next(i for i, x in enumerate(flat) if x)
    except StopIteration:
        return 0
    a, b = divmod(edge, k)
    best = -1

    def paths(v, seen, edges):
        nonlocal best
        if flat[v * k + a]:
            chosen = edges + (v * k + a,)
            rem = list(flat)
            for e in chosen:
                rem[e] -= 1
            best = max(best, 1 + cycle_max(k, tuple(rem)))
        for u in range(k):
            if u not in seen and flat[v * k + u]:
                paths(u, seen | {u}, edges + (v * k + u,))

    paths(b, {a, b}, (edge,))
    assert best >= 0, ('unbalanced graph', k, flat)
    return best


def distance_from_matrix(flat):
    k = int(sqrt(len(flat)))
    off = tuple(0 if i // k == i % k else x for i, x in enumerate(flat))
    m = sum(off)
    return m - cycle_max(k, off)


def witness_heap(w):
    """Realize a feasible perfect-tree depth word by deterministic frontier choices."""
    n = len(w)
    d = depths(n)
    a = [None] * n
    available = {0}
    for value, depth in enumerate(w, 1):
        i = min(i for i in available if d[i] == depth)
        available.remove(i)
        a[i] = value
        available.update(j for j in (2 * i + 1, 2 * i + 2) if j < n)
    assert is_heap(a) and depth_word(a) == tuple(w)
    return a


def word_bfs(target):
    """Independent exact shortest paths in the full arbitrary-transposition graph."""
    dist = {target: 0}
    queue = deque([target])
    pairs = [(i, j) for i in range(len(target)) for j in range(i + 1, len(target))]
    while queue:
        w = queue.popleft()
        for i, j in pairs:
            if w[i] == w[j]:
                continue
            q = list(w)
            q[i], q[j] = q[j], q[i]
            q = tuple(q)
            if q not in dist:
                dist[q] = dist[w] + 1
                queue.append(q)
    return dist


def hook_count(n):
    sizes = [1] * n
    for i in reversed(range(1, n)):
        sizes[(i - 1) // 2] += sizes[i]
    count = factorial(n)
    product = 1
    for size in sizes:
        product *= size
    return count // product


def perfect_words(h):
    k = h + 1
    n = 2 ** k - 1
    r = [1] + [0] * h
    w = [0]

    def visit(weight):
        if len(w) == n:
            yield tuple(w), weight
            return
        for d in range(1, k):
            available = 2 * r[d - 1] - r[d]
            if available:
                r[d] += 1
                w.append(d)
                yield from visit(weight * available)
                w.pop()
                r[d] -= 1

    yield from visit(1)


def tiny_verification():
    checks = []
    for n in range(1, 9):
        bfs = word_bfs(depths(n))
        for w, s in bfs.items():
            assert distance_from_matrix(matrix(w)) == s
        heaps = 0
        joint = Counter()
        for a in permutations(range(1, n + 1)):
            if is_heap(a):
                heaps += 1
                w = depth_word(a)
                s = distance_from_matrix(matrix(w))
                assert s == bfs[w]
                joint[inv(w), s] += 1
        assert heaps == hook_count(n)
        checks.append({'n': n, 'heaps': heaps, 'full_word_graph_states': len(bfs),
                       'joint_I_S': [[i, s, count] for (i, s), count in sorted(joint.items())]})
    return checks


def exhaustive15():
    # The root is already correct. An optimum can fix it throughout: its loop
    # can always be split off from any destination cycle, increasing cycle count.
    bfs = word_bfs(depths(15)[1:])
    for tail, s in bfs.items():
        assert distance_from_matrix(matrix((0,) + tail)) == s
    records = []
    for w, weight in perfect_words(3):
        flat = matrix(w)
        s = distance_from_matrix(flat)
        assert s == bfs[w[1:]]
        records.append({'word': list(w), 'weight': weight, 'I': inv(w), 'S': s,
                        'M': sum(flat) - sum(flat[i * 4 + i] for i in range(4)),
                        'matrix': [list(flat[i * 4:(i + 1) * 4]) for i in range(4)],
                        'heap': witness_heap(w)})
    assert sum(r['weight'] for r in records) == hook_count(15)
    by_i = defaultdict(list)
    by_m = defaultdict(list)
    by_s = defaultdict(list)
    for r in records:
        by_i[r['I']].append(r)
        by_m[r['M']].append(r)
        by_s[r['S']].append(r)
    same_i = []
    for i, rs in sorted(by_i.items()):
        lo, hi = min(rs, key=lambda r: r['S']), max(rs, key=lambda r: r['S'])
        if lo['S'] < hi['S']:
            same_i.append({'I': i, 'low': lo, 'high': hi})
    same_m = []
    for m, rs in sorted(by_m.items()):
        lo, hi = min(rs, key=lambda r: r['S']), max(rs, key=lambda r: r['S'])
        if lo['S'] < hi['S']:
            same_m.append({'M': m, 'low': lo, 'high': hi})
    return {'depth_words': len(records), 'bfs_states_root_fixed': len(bfs),
            'weighted_heaps': sum(r['weight'] for r in records),
            'same_I_different_S': same_i, 'same_M_different_S': same_m,
            'I_ranges_by_S': [{'S': s, 'min_I': min(r['I'] for r in rs),
                              'max_I': max(r['I'] for r in rs)} for s, rs in sorted(by_s.items())],
            'records': records}


def matrix_counterexample31():
    """One actual heap per reachable matrix suffices to find equal-M examples."""
    k, n = 5, 31
    states = {(1,) + (0,) * (k * k - 1): (0,)}
    for rank in range(2, n + 1):
        new = {}
        needed = rank.bit_length() - 1
        for flat, w in states.items():
            r = [sum(flat[d * k:(d + 1) * k]) for d in range(k)]
            for d in range(1, k):
                if 2 * r[d - 1] > r[d]:
                    f = list(flat)
                    f[d * k + needed] += 1
                    new.setdefault(tuple(f), w + (d,))
        states = new
    by_m = defaultdict(list)
    for flat, w in states.items():
        m = n - sum(flat[d * k + d] for d in range(k))
        by_m[m].append({'I': inv(w), 'S': distance_from_matrix(flat), 'M': m,
                       'word': list(w), 'heap': witness_heap(w),
                       'matrix': [list(flat[d * k:(d + 1) * k]) for d in range(k)]})
    for m, rs in sorted(by_m.items()):
        lo, hi = min(rs, key=lambda r: r['S']), max(rs, key=lambda r: r['S'])
        if lo['S'] < hi['S']:
            return {'M': m, 'low': lo, 'high': hi}
    raise AssertionError('Expected a counterexample')


def exact_distribution(h):
    """Weighted frontier DP, aggregated by current-depth / destination-depth table.

    At each state record (number of heaps, sum I, sum I^2). Inserting next rank
    at depth d adds sum(r[e] for e>d) inversions. Multiplicity of choices is
    2*r[d-1]-r[d]. All arithmetic is exact integers.
    """
    k = h + 1
    n = 2 ** k - 1
    states = {(1,) + (0,) * (k * k - 1): (1, 0, 0)}
    peak = 1
    for rank in range(2, n + 1):
        new = {}
        needed = rank.bit_length() - 1
        for flat, (count, total, total2) in states.items():
            r = [sum(flat[d * k:(d + 1) * k]) for d in range(k)]
            extra = 0
            for d in reversed(range(1, k)):
                available = 2 * r[d - 1] - r[d]
                if available:
                    f = list(flat)
                    f[d * k + needed] += 1
                    f = tuple(f)
                    old = new.get(f, (0, 0, 0))
                    new[f] = (old[0] + available * count,
                              old[1] + available * (total + count * extra),
                              old[2] + available * (total2 + 2 * extra * total + count * extra * extra))
                extra += r[d]
        states = new
        peak = max(peak, len(states))
    joint = Counter()
    total_count = total_i = total_i2 = total_s = total_s2 = total_is = 0
    for flat, (count, isum, i2sum) in states.items():
        s = distance_from_matrix(flat)
        m = n - sum(flat[d * k + d] for d in range(k))
        joint[s, m] += count
        total_count += count
        total_i += isum
        total_i2 += i2sum
        total_s += count * s
        total_s2 += count * s * s
        total_is += isum * s
        assert (m + 1) // 2 <= s <= m
    assert total_count == hook_count(n)
    ei, es = Fraction(total_i, total_count), Fraction(total_s, total_count)
    vi = Fraction(total_i2, total_count) - ei * ei
    vs = Fraction(total_s2, total_count) - es * es
    cov = Fraction(total_is, total_count) - ei * es
    corr = float(cov) / sqrt(float(vi * vs)) if vi and vs else None
    em = Fraction(sum(m * count for (s, m), count in joint.items()), total_count)
    vm = Fraction(sum(m * m * count for (s, m), count in joint.items()), total_count) - em * em
    cov_ms = Fraction(sum(m * s * count for (s, m), count in joint.items()), total_count) - em * es
    corr_ms = float(cov_ms) / sqrt(float(vm * vs)) if vm and vs else None
    return {'n': n, 'height': h, 'heaps': total_count,
            'final_matrices': len(states), 'peak_states': peak,
            'E_I': str(ei), 'E_I_decimal': float(ei),
            'E_S': str(es), 'E_S_decimal': float(es), 'E_S_over_n': float(es / n),
            'Var_I': str(vi), 'Var_S': str(vs), 'Cov_I_S': str(cov),
            'correlation_I_S': corr,
            'E_M': str(em), 'E_M_decimal': float(em),
            'correlation_M_S': corr_ms,
            'joint_S_M': [[s, m, count] for (s, m), count in sorted(joint.items())]}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--max-height', type=int, default=4)
    ap.add_argument('--output', default='repair/results/arbitrary-swaps.json')
    args = ap.parse_args()
    if args.max_height < 3:
        ap.error('--max-height must be at least 3 for the independent checks')
    results = {'model': 'arbitrary swaps, intermediate heap validity not required',
               'tiny_checks': tiny_verification()}
    print('Exhaustive permutation checks through n=8 passed.', flush=True)
    results['exhaustive_n15'] = exhaustive15()
    results['same_M_counterexample_n31'] = matrix_counterexample31()
    print('All 279 depth words at n=15 checked against independent 45,045-state BFS.', flush=True)
    results['exact_distributions'] = []
    for h in range(1, args.max_height + 1):
        row = exact_distribution(h)
        results['exact_distributions'].append(row)
        print(json.dumps({key: row[key] for key in ('n', 'heaps', 'final_matrices', 'E_I_decimal', 'E_S_decimal', 'correlation_I_S')}), flush=True)
    # Cross-check the independently enumerated 15-node words against the DP.
    records = results['exhaustive_n15']['records']
    row = next(r for r in results['exact_distributions'] if r['n'] == 15)
    for field in ('I', 'S'):
        assert Fraction(sum(r['weight'] * r[field] for r in records), row['heaps']) == Fraction(row['E_' + field])
    joint = Counter()
    for r in records:
        joint[r['S'], r['M']] += r['weight']
    assert [[s, m, c] for (s, m), c in sorted(joint.items())] == row['joint_S_M']
    with open(args.output, 'w') as f:
        json.dump(results, f, indent=2)
        f.write('\n')
    print('All checks passed; wrote ' + args.output, flush=True)


if __name__ == '__main__':
    main()
