"""Exact finite variance from tree-automorphism orbits of indicator pairs."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache

from inversions.covariance_races import eligible_pairs


def first_pair_orbits(h):
    """Canonical shallower/deeper positions and their orbit sizes (1-based)."""
    for d in range(1, h):
        for e in range(d+1, h+1):
            for a in range(d):
                ancestor = 1 << a
                u = (2*ancestor) << (d-a-1)
                v = (2*ancestor+1) << (e-a-1)
                yield (u, v), 2**(d+e-a-1)


def marked_shape(h, first, second):
    marks = {}
    nodes = set()
    for bit, vertex in zip((1, 2, 4, 8), first+second):
        marks[vertex] = marks.get(vertex, 0) | bit
        while vertex:
            nodes.add(vertex)
            vertex //= 2
    root = 1
    while (2*root in nodes) != (2*root+1 in nodes):
        root = 2*root if 2*root in nodes else 2*root+1

    def visit(vertex):
        children = tuple(sorted(visit(child) for child in (2*vertex, 2*vertex+1)
                                if child in nodes))
        return h-(vertex.bit_length()-1), marks.get(vertex, 0), children
    return visit(root)


@cache
def shape_probability(shape):
    """Exact two-event probability on the canonical marked clock tree."""
    rates, parents, tags = [], [], []
    def append(node, parent):
        height, marks, children = node
        index = len(rates)
        rates.append(2**(height+1)-1)
        parents.append(parent)
        tags.append(marks)
        for child in children:
            append(child, index)
    append(shape, None)
    tag_masks = [sum(1 << i for i, marks in enumerate(tags) if marks & bit)
                 for bit in (1, 2, 4, 8)]
    events = [(tag_masks[0], tag_masks[1]), (tag_masks[2], tag_masks[3])]

    @cache
    def race(mask):
        if any(mask & shallower and not mask & deeper for shallower, deeper in events):
            return Fraction(0)
        if all(mask & deeper for _, deeper in events):
            return Fraction(1)
        frontier = [i for i in range(1, len(rates))
                    if not mask & (1 << i) and mask & (1 << parents[i])]
        total = sum(rates[i] for i in frontier)
        return sum((Fraction(rates[i], total)*race(mask | (1 << i))
                    for i in frontier), Fraction(0))
    return race(1)


def exact_variance(h):
    n = 2**(h+1)-1
    pairs = [(u+1, v+1) for u, v in eligible_pairs(n)]
    counts = Counter()
    mean = Fraction(0)
    for first, multiplicity in first_pair_orbits(h):
        mean += multiplicity*shape_probability(marked_shape(h, first, first))
        local = Counter(marked_shape(h, first, second) for second in pairs)
        for shape, count in local.items():
            counts[shape] += multiplicity*count
    assert sum(counts.values()) == len(pairs)**2
    second = sum((count*shape_probability(shape) for shape, count in counts.items()), Fraction(0))
    return {'height': h, 'n': n, 'eligible_pairs': len(pairs),
            'joint_shape_types': len(counts), 'mean': str(mean),
            'variance': str(second-mean**2)}


def verify():
    from inversions.heap_level_inversions import moments
    for h in range(1, 5):
        result = exact_variance(h)
        expected = moments(result['n'])
        assert result['mean'] == expected['mean']
        assert result['variance'] == expected['variance']


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--heights', type=int, nargs='+', default=[4, 5, 6])
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    if any(h < 1 for h in args.heights):
        parser.error('heights must be positive')
    if args.verify:
        verify()
    print(json.dumps({'verified': args.verify,
                      'results': [exact_variance(h) for h in args.heights]}, indent=2))
