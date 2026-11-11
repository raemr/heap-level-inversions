"""Exact weighted-heap checks and certified examples for bounded height weights."""
import argparse
import json
from fractions import Fraction as F
from itertools import permutations
from math import prod

from inversions.covariance_races import eligible_pairs, joint_probability
from inversions.heap_level_inversions import shape_data
from inversions.variance_certificate import Dyadic, Rational, recursive_variance, path_error
from inversions.variance_limit import block_variance, tail_bound
from inversions.mean_products import outward_decimal

WEIGHTS = {
    'all': lambda r, s: F(1),
    'adjacent': lambda r, s: F(r == s+1),
    'parent_height_leaf': lambda r, s: F((r, s) == (1, 0)),
    'discounted_gap': lambda r, s: F(1, 2**(r-s-1)),
    'signed_gap': lambda r, s: F((-1)**(r-s)),
    'delayed_signed': lambda r, s: F(1 if (r,s)==(3,2) else -1 if (r,s)==(4,2) else 0),
    'zero': lambda r, s: F(0),
}


def frontier_moments(h, weight):
    n = 2**(h+1)-1
    widths, types, initial = shape_data(n)
    layer = {initial: (1, F(0), F(0))}
    for _ in range(n):
        nxt = {}
        for state, (count, first, second) in layer.items():
            assigned = list(widths)
            for t, multiplicity in enumerate(state):
                for depth, remaining in enumerate(types[t][2]):
                    assigned[depth] -= multiplicity*remaining
            for t, multiplicity in enumerate(state):
                if not multiplicity:
                    continue
                depth, children, _ = types[t]
                added = sum((assigned[e]*weight(h-depth, h-e)
                             for e in range(depth+1, h+1)), F(0))
                new = list(state)
                new[t] -= 1
                for child in children:
                    new[child] += 1
                key = tuple(new)
                a, b, c = nxt.get(key, (0, F(0), F(0)))
                nxt[key] = (a+count*multiplicity,
                            b+multiplicity*(first+count*added),
                            c+multiplicity*(second+2*added*first+count*added**2))
        layer = nxt
    count, first, second = next(iter(layer.values()))
    return first/count, second/count-(first/count)**2


def race_moments(h, weight):
    n = 2**(h+1)-1
    heights = [h-((v+1).bit_length()-1) for v in range(n)]
    pairs = [(pair, weight(heights[pair[0]], heights[pair[1]]))
             for pair in eligible_pairs(n)]
    pairs = [(pair, w) for pair, w in pairs if w]
    mean, second = F(0), F(0)
    for i, (pair, w) in enumerate(pairs):
        p, _ = joint_probability(n, [pair])
        mean += w*p
        second += w*w*p
        for other, w2 in pairs[i+1:]:
            p, _ = joint_probability(n, [pair, other])
            second += 2*w*w2*p
    return mean, second-mean*mean


def brute_moments(h, weight):
    n = 2**(h+1)-1
    depths = [(v+1).bit_length()-1 for v in range(n)]
    values = []
    for labels in permutations(range(n)):
        if any(labels[(v-1)//2] > labels[v] for v in range(1, n)):
            continue
        values.append(sum((weight(h-depths[u], h-depths[v])
                           for u in range(n) for v in range(n)
                           if depths[u] < depths[v] and labels[u] > labels[v]), F(0)))
    mean = sum(values)/len(values)
    return mean, sum(x*x for x in values)/len(values)-mean*mean


def verify():
    checks = []
    # Three genuinely different calculations: linear-extension frontier,
    # joint exponential races, and direct enumeration of valid labelings.
    for name, weight in WEIGHTS.items():
        for h in ((1, 2, 3, 4) if name == 'delayed_signed' else (1, 2, 3)):
            actual = frontier_moments(h, weight)
            assert actual == race_moments(h, weight), (name, h)
            if h <= 2:
                assert actual == brute_moments(h, weight), (name, h)
            checks.append({'weight': name, 'n': 2**(h+1)-1,
                           'mean': str(actual[0]), 'variance': str(actual[1])})
        # Recursive subtree covariances versus independent pair-type Laplace sums.
        for K, L in ((0, 2), (1, 3), (2, 4)):
            actual = recursive_variance(K, L, Rational(), weight)
            expected = block_variance(K, L, exact=True, weight=weight)
            assert actual == expected, (name, K, L)
            if name == 'all':
                assert actual == recursive_variance(K, L, Rational())
    return checks


def certificate(weight, K=24, L=96, bits=224, bound=F(1)):
    op = Dyadic(bits)
    lo, hi = recursive_variance(K, L, op, weight)
    path = bound**2*path_error(K, L)
    tail = bound**2*tail_bound(K)
    lower, upper = max(F(0), F(lo, op.scale)-path), F(hi, op.scale)+path+tail
    return {'K': K, 'L': L, 'bits': bits, 'weight_bound': str(bound),
            'lower_exact': str(lower), 'upper_exact': str(upper),
            'lower_decimal_outward': outward_decimal(lower, 18),
            'upper_decimal_outward': outward_decimal(upper, 18, True)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--certify', action='store_true')
    args = parser.parse_args()
    result = {'verification_passed': args.verify}
    if args.verify:
        result['exact_checks'] = verify()
    if args.certify:
        result['certificates'] = {name: certificate(weight)
                                  for name, weight in WEIGHTS.items() if name != 'zero'}
    print(json.dumps(result, indent=2))
