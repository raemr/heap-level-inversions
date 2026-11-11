"""Deterministic linear-time repair of a distinct-label perfect binary heap.

Intermediate states need not be heaps. Swaps are arbitrary two-position
transpositions. No sorting oracle or hash-table lookup is used in repair.
See notes/repair-localization.md. Run with --verify; standard library only.
"""
import argparse
import heapq
import json
import random


def select(values, k):
    if len(values) <= 5:
        return sorted(values)[k]
    medians = []
    for start in range(0, len(values), 5):
        group = sorted(values[start:start+5])
        medians.append(group[len(group)//2])
    pivot = select(medians, len(medians)//2)
    low = [x for x in values if x < pivot]
    high = [x for x in values if x > pivot]
    if k < len(low):
        return select(low, k)
    if k == len(low):
        return pivot
    return select(high, k-len(low)-1)


def target_heights(values):
    target = [None]*len(values)
    records = list(zip(values, range(len(values))))
    height = 0
    while records:
        keep = (len(records)-1)//2
        pivot = select(records, keep)
        for record in records:
            if record >= pivot:
                target[record[1]] = height
        records = [record for record in records if record < pivot]
        height += 1
    return target


def downward(matrix):
    return sum(matrix[i][j] for i in range(len(matrix)) for j in range(i))


def defect(matrix, last_collapsed=None):
    q = len(matrix)
    stop = q if last_collapsed is None else last_collapsed+1
    return sum((j-i)*max(0, matrix[j][i]-matrix[i][j])
               for i in range(stop) for j in range(i+2, q))


def collapse(matrix, last):
    """Collapse ordered colors 0,...,last to color zero."""
    q = len(matrix)
    result = [[0]*(q-last) for _ in range(q-last)]
    for i in range(q):
        for j in range(q):
            result[max(0, i-last)][max(0, j-last)] += matrix[i][j]
    return result


def cycle_plan(matrix):
    q = len(matrix)
    residual = [row[:] for row in matrix]
    cycles = []
    for i in range(q):
        residual[i][i] = 0

    def take(cycle):
        edges = list(zip(cycle, cycle[1:]+cycle[:1]))
        amount = min(residual[i][j] for i, j in edges)
        if amount:
            for i, j in edges:
                residual[i][j] -= amount
            cycles.append((cycle, amount))

    for i in range(q):
        for j in range(i+1, q):
            take([i, j])
    for i in range(q):
        for j in range(i+2, q):
            take([i]+list(range(j, i, -1)))
    while any(any(row) for row in residual):
        v = next(i for i in range(q) if any(residual[i]))
        path, seen = [], [-1]*q
        while seen[v] < 0:
            seen[v] = len(path)
            path.append(v)
            v = next(j for j in range(q) if residual[v][j])
        take(path[seen[v]:])
    return cycles


def plan_cost(matrix):
    return sum((len(cycle)-1)*amount for cycle, amount in cycle_plan(matrix))


def repair(values):
    """Return repaired copy, swap list, and original level-transport matrix.

    Input precondition: distinct comparable keys and positive perfect size.
    A heap input is needed only for the probabilistic conclusions.
    """
    n = len(values)
    if n == 0 or n & (n+1):
        raise ValueError('Expected a positive perfect-tree size 2^q-1')
    h, q = n.bit_length()-1, n.bit_length()
    target = target_heights(values)
    queues = [[[] for _ in range(q)] for _ in range(q)]
    for pos in range(n):
        current = h-((pos+1).bit_length()-1)
        queues[current][target[pos]].append(pos)
    matrix = [[len(cell) for cell in row] for row in queues]
    output, swaps = list(values), []
    for cycle, amount in cycle_plan(matrix):
        for _ in range(amount):
            positions = [queues[i][j].pop() for i, j in
                         zip(cycle, cycle[1:]+cycle[:1])]
            for pos in positions[1:]:
                anchor = positions[0]
                output[anchor], output[pos] = output[pos], output[anchor]
                swaps.append((anchor, pos))
    return output, swaps, matrix


def verify():
    from repair.arbitrary_swaps import perfect_words, witness_heap, distance_from_matrix
    count = 0

    def check(values, exact=False):
        output, swaps, matrix = repair(values)
        assert sorted(output) == sorted(values)
        replay = list(values)
        for i, j in swaps:
            replay[i], replay[j] = replay[j], replay[i]
        assert replay == output
        for d in range(len(matrix)-1):
            assert max(output[2**d-1:2**(d+1)-1]) < min(
                output[2**(d+1)-1:2**(d+2)-1])
        assert len(swaps) == plan_cost(matrix)
        assert downward(matrix) <= len(swaps) <= downward(matrix)+defect(matrix)
        if exact:
            optimum = distance_from_matrix(tuple(x for row in matrix for x in row))
            assert optimum == len(swaps), (values, optimum, len(swaps))

    for h in range(4):
        for word, _ in perfect_words(h):
            check(witness_heap(word), True)
            count += 1
    rng = random.Random(78392)
    for h in range(1, 13):
        for _ in range(30):
            values = rng.sample(range(10*2**(h+1)), 2**(h+1)-1)
            heapq.heapify(values)
            check(values)
            count += 1
    return {'executed_repairs': count, 'exhaustive_depth_words_through_n': 15,
            'exact_optimality_through_n': 15,
            'random_heaps_through_n': 8191, 'seed': 78392,
            'status': 'finite correctness checks; asymptotic claims rely on the proof'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    if args.verify:
        print(json.dumps(verify(), indent=2))
    else:
        parser.print_help()
