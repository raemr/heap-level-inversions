"""Independent finite checks for the localization lemmas and DST truncations.

These checks do not replace the proofs in notes/repair-localization.md.
Run with --verify. All calculations here are exact; standard library only.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import json
import random
from repair.arbitrary_swaps import distance_from_matrix, cycle_max
from repair.linear_repair import downward, defect, collapse, plan_cost


def excess(matrix):
    return distance_from_matrix(tuple(x for row in matrix for x in row))-downward(matrix)


def parked(stream, k):
    occupied = set()
    for vertex in stream:
        path = [vertex]
        while vertex:
            vertex = (vertex-1)//2
            path.append(vertex)
        for vertex in reversed(path):
            if vertex not in occupied:
                occupied.add(vertex)
                break
        if len(occupied) == k:
            break
    return occupied


def exact_tau(depth):
    """First 2^(depth+1)-1 insertions of the infinite fair-bit DST.

    Keep actual depths through depth; aggregate deeper positions. Vacant top
    positions are filled from the deep target bucket. State weights are
    integers over the common denominator (2^(depth+1))^rank.
    """
    q = depth+2
    size = 2**(depth+1)-1
    denominator = 2**(depth+1)
    states = {(0,)*(q*q): 1}
    for rank in range(1, size+1):
        target = depth+1-(rank.bit_length()-1)
        following = defaultdict(int)
        for flat, mass in states.items():
            occupied = [sum(flat[(depth+1-d)*q:(depth+2-d)*q])
                        for d in range(depth+1)]
            weights = [((1-occupied[0]) if d == 0 else
                        (2*occupied[d-1]-occupied[d]))*2**(depth+1-d)
                       for d in range(depth+1)]
            assert min(weights) >= 0 and sum(weights) <= denominator
            for d, weight in enumerate(weights+[denominator-sum(weights)]):
                if weight:
                    updated = list(flat)
                    updated[max(0, depth+1-d)*q+target] += 1
                    following[tuple(updated)] += mass*weight
        states = following
    numerator = total = 0
    for flat, mass in states.items():
        matrix = [list(flat[i*q:(i+1)*q]) for i in range(q)]
        for d in range(depth+1):
            i = depth+1-d
            matrix[i][0] = 2**d-sum(matrix[i])
        assert all(sum(matrix[i]) == sum(row[i] for row in matrix) for i in range(q))
        numerator += mass*excess(matrix)
        total += mass
    assert total == denominator**size
    return Q(numerator, total), len(states)


def verify():
    rng = random.Random(51291)
    comparisons = 0
    for q in range(3, 7):
        for _ in range(40):
            matrix = [[0]*q for _ in range(q)]
            for _ in range(4):
                cycle = rng.sample(range(q), rng.randrange(2, q+1))
                for i, j in zip(cycle, cycle[1:]+cycle[:1]):
                    matrix[i][j] += 1
            original = excess(matrix)
            assert 0 <= original <= plan_cost(matrix)-downward(matrix) <= defect(matrix)
            for last in range(1, q-1):
                coarse = excess(collapse(matrix, last))
                assert 0 <= original-coarse <= defect(matrix, last)
                comparisons += 1
            cycle_max.cache_clear()
    deletion_checks = 0
    for stream in product(range(7), repeat=5):
        for k in range(1, 4):
            original = parked(stream, k)
            for pos in range(5):
                modified = parked(stream[:pos]+stream[pos+1:], k)
                assert len(original-modified) <= 1 and len(modified-original) <= 1
                deletion_checks += 1
    truncations = {}
    for depth, expected in [(2, Q(1, 32)), (3, Q(4633925, 33554432))]:
        value, states = exact_tau(depth)
        assert value == expected
        truncations[str(depth)] = {'tau_exact': str(value), 'terminal_states': states}
    return {'balanced_matrix_localization_checks': comparisons,
            'stopped_profile_deletion_checks': deletion_checks,
            'DST_truncations': truncations,
            'status': 'exact finite checks, not a numerical certificate for the infinite constant'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--depth', type=int, default=None)
    args = parser.parse_args()
    if args.verify:
        print(json.dumps(verify(), indent=2))
    elif args.depth is not None:
        value, states = exact_tau(args.depth)
        print(json.dumps({'depth': args.depth, 'tau_exact': str(value), 'states': states}, indent=2))
    else:
        parser.print_help()
