"""Exact joint inversion probabilities on unions of at most four root paths."""
import argparse
import json
from fractions import Fraction
from functools import cache


def eligible_pairs(n):
    depths = [(i+1).bit_length()-1 for i in range(n)]
    pairs = []
    for v in range(n):
        ancestors = set()
        p = v
        while p:
            p = (p-1)//2
            ancestors.add(p)
        pairs.extend((u, v) for u in range(n)
                     if depths[u] < depths[v] and u not in ancestors)
    return pairs


def joint_probability(n, constraints):
    """Each (u,v) requires completion of v before u. Includes shared endpoints."""
    sizes = [1]*n
    for v in range(n-1, 0, -1):
        sizes[(v-1)//2] += sizes[v]
    union = {0}
    for pair in constraints:
        for vertex in pair:
            while vertex:
                union.add(vertex)
                vertex = (vertex-1)//2
    nodes = sorted(union)
    index = {v: i for i, v in enumerate(nodes)}
    parents = [None if v == 0 else index[(v-1)//2] for v in nodes]
    events = [(1 << index[u], 1 << index[v]) for u, v in constraints]

    @cache
    def race(mask):
        if any(mask & u and not mask & v for u, v in events):
            return Fraction(0)
        if all(mask & v for _, v in events):
            return Fraction(1)
        frontier = [i for i in range(1, len(nodes))
                    if not mask & (1 << i) and mask & (1 << parents[i])]
        total = sum(sizes[nodes[i]] for i in frontier)
        return sum((Fraction(sizes[nodes[i]], total)*race(mask | (1 << i))
                    for i in frontier), Fraction(0))

    return race(1), race.cache_info().currsize


def moments_by_joint_races(n):
    pairs = eligible_pairs(n)
    mean = Fraction(0)
    second = Fraction(0)
    states = 0
    for i, pair in enumerate(pairs):
        probability, count = joint_probability(n, [pair])
        states += count
        mean += probability
        second += probability
        for other in pairs[i+1:]:
            probability, count = joint_probability(n, [pair, other])
            states += count
            second += 2*probability
    return {'n': n, 'eligible_pairs': len(pairs), 'mean': str(mean),
            'variance': str(second-mean**2), 'total_race_states': states}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--nodes', type=int, nargs='+', default=[5, 7, 15])
    p.add_argument('--verify', action='store_true')
    args = p.parse_args()
    results = []
    for n in args.nodes:
        if n < 1:
            p.error('nodes must be positive')
        result = moments_by_joint_races(n)
        if args.verify:
            from inversions.heap_level_inversions import moments
            expected = moments(n)
            assert result['mean'] == expected['mean']
            assert result['variance'] == expected['variance']
        results.append(result)
    print(json.dumps({'verification_passed': args.verify, 'results': results}, indent=2))
