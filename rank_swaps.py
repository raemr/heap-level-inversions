"""Convert a binary min-heap to level order using exactly I rank-adjacent swaps.

Consecutive ranks refer to the current numeric ordering, not neighboring array
positions. The algorithm preserves heap validity after every swap.
"""
import argparse
import json
from collections import deque
from itertools import permutations


def is_heap(values):
    return all(values[(v-1)//2] < values[v] for v in range(1, len(values)))


def depth_word(values):
    return [(v+1).bit_length()-1 for v in sorted(range(len(values)), key=values.__getitem__)]


def inversions(values):
    word = depth_word(values)
    return sum(word[i] > word[j] for i in range(len(word)) for j in range(i+1, len(word)))


def to_level_order(values):
    """Return final heap and list of swapped zero-based vertex-index pairs."""
    values = list(values)
    if len(set(values)) != len(values) or not is_heap(values):
        raise ValueError('Expected a min-heap with distinct values')
    order = sorted(range(len(values)), key=values.__getitem__)
    depths = [(v+1).bit_length()-1 for v in range(len(values))]
    swaps = []
    # Stable insertion sort of the vertices by depth, in increasing-label order.
    for i in range(1, len(order)):
        j = i
        while j and depths[order[j-1]] > depths[order[j]]:
            u, v = order[j-1], order[j]
            values[u], values[v] = values[v], values[u]
            order[j-1], order[j] = order[j], order[j-1]
            swaps.append((u, v))
            j -= 1
    return values, swaps


def verify(max_n=8):
    results = []
    for n in range(1, max_n+1):
        heaps = {p for p in permutations(range(n)) if is_heap(p)}
        targets = {p for p in heaps if inversions(p) == 0}
        # Independent multi-source graph search computes optimal distances.
        distances = {p: 0 for p in targets}
        queue = deque(targets)
        while queue:
            p = queue.popleft()
            positions = [0]*n
            for v, value in enumerate(p):
                positions[value] = v
            for k in range(n-1):
                q = list(p)
                u, v = positions[k], positions[k+1]
                q[u], q[v] = q[v], q[u]
                q = tuple(q)
                if q in heaps and q not in distances:
                    distances[q] = distances[p]+1
                    queue.append(q)
        assert len(distances) == len(heaps)
        for p in heaps:
            inv = inversions(p)
            assert distances[p] == inv, (n, p)
            final, swaps = to_level_order(p)
            assert len(swaps) == inv
            current = list(p)
            for step, (u, v) in enumerate(swaps, 1):
                assert abs(current[u]-current[v]) == 1
                current[u], current[v] = current[v], current[u]
                assert is_heap(current)
                assert inversions(current) == inv-step
            assert current == final and inversions(final) == 0
        results.append({'n': n, 'heaps_checked': len(heaps), 'LOHs': len(targets)})
    # Nonconsecutive numeric values: adjacency is by rank, not numeric gap.
    final, swaps = to_level_order([1, 2, 99, 3, 98])
    assert len(swaps) == 2 and inversions(final) == 0
    return results


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify', action='store_true')
    p.add_argument('--heap', type=int, nargs='+', default=[1, 2, 5, 3, 4])
    args = p.parse_args()
    result = {'checks': verify() if args.verify else None}
    final, swaps = to_level_order(args.heap)
    result.update({'input': args.heap, 'inversions': inversions(args.heap),
                   'final': final, 'swaps_zero_based': swaps})
    print(json.dumps(result, indent=2))
