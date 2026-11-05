"""Exact audit of local-order comparison certificates, not a fast sorter.

For product partitions of sorted axes, retain a chain through each fully
sorted tile and the ordinary row/column grid edges. Every directed path
visits a monotone path of tiles, so its length is at most n*(a+b), where
a,b are the largest axis-block lengths. The sharper dynamic-programming
bound below charges each visited tile's area.

On X_i=n*i,Y_j=(n+1)*j, sums sort by (i+j,j). Even granting all comparisons
between different antidiagonals, each antidiagonal is a disjoint union of
within-tile chains. Its extension count is exactly the multinomial of the
chain lengths. Multiply those counts for the whole certificate.

Local orders in this verifier are obtained by explicit comparison sorting.
The proof grants them for free; the code makes no fast preprocessing claim.
Known fast block-order construction is attributed in the transformations
note. Counts concern abstract linear extensions, not realizable sum orders.
"""
import argparse
from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json
from math import factorial, prod


def partitions(n):
    """All contiguous partitions, represented by boundary arrays."""
    for mask in range(1 << (n-1)):
        yield [0]+[i for i in range(1, n) if mask >> (i-1) & 1]+[n]


def uniform_cuts(n, block_size):
    if n < 1 or block_size < 1:
        raise ValueError('positive length and block size required')
    return list(range(0, n, block_size))+[n]


def _validate(x, y, rows, cols):
    n = len(x)
    if n < 1 or len(y) != n:
        raise ValueError('nonempty equal-length axes required')
    if any(a > b for values in (x, y) for a, b in zip(values, values[1:])):
        raise ValueError('sorted axes required')
    for cuts in (rows, cols):
        if cuts[0] != 0 or cuts[-1] != n or any(a >= b for a, b in zip(cuts, cuts[1:])):
            raise ValueError('strict partition of [0,n] required')


def tile_height_bound(n, rows, cols):
    """Maximum total area of a monotone tile path, including partial tiles."""
    areas = []
    for p, (lo, hi) in enumerate(zip(rows, rows[1:])):
        row = []
        for q, (left, right) in enumerate(zip(cols, cols[1:])):
            prior = max(areas[p-1][q] if p else 0, row[q-1] if q else 0)
            row.append(prior+(hi-lo)*(right-left))
        areas.append(row)
    bound = areas[-1][-1]
    a = max(v-u for u, v in zip(rows, rows[1:]))
    b = max(v-u for u, v in zip(cols, cols[1:]))
    assert bound <= n*(a+b)
    return bound


def local_certificate(x, y, rows, cols):
    """Build only grid edges and full within-tile chains; sorting is explicit."""
    _validate(x, y, rows, cols)
    n = len(x)
    keys = [(x[i]+y[j], i, j) for i in range(n) for j in range(n)]
    edges = set()
    for i, j in product(range(n), repeat=2):
        v = i*n+j
        if i+1 < n:
            edges.add((v, v+n))
        if j+1 < n:
            edges.add((v, v+1))
    for lo, hi in zip(rows, rows[1:]):
        for left, right in zip(cols, cols[1:]):
            order = sorted((i*n+j for i in range(lo, hi) for j in range(left, right)),
                           key=keys.__getitem__)
            edges.update(zip(order, order[1:]))
    assert all(keys[u] < keys[v] for u, v in edges)
    return sorted(edges)


def dag_height(size, edges):
    adjacency = [[] for _ in range(size)]
    indegree, height = [0]*size, [1]*size
    for u, v in edges:
        adjacency[u].append(v)
        indegree[v] += 1
    ready = deque(v for v in range(size) if indegree[v] == 0)
    visited = 0
    while ready:
        u = ready.popleft()
        visited += 1
        for v in adjacency[u]:
            height[v] = max(height[v], height[u]+1)
            indegree[v] -= 1
            if indegree[v] == 0:
                ready.append(v)
    assert visited == size
    return max(height)


def exact_extensions(size, edges):
    """Small-instance subset DP, not an algorithmic primitive."""
    if size > 40:
        raise ValueError('exact subset enumeration is verification-only')
    parents = [0]*size
    for u, v in edges:
        parents[v] |= 1 << u

    @lru_cache(None)
    def count(done):
        if done == (1 << size)-1:
            return 1
        return sum(count(done | (1 << v)) for v, mask in enumerate(parents)
                   if not (done >> v & 1) and mask & done == mask)

    return count(0)


def diagonal_certificate(n, rows, cols):
    """Explicit graph granting every cross-antidiagonal comparison for testing."""
    x, y = [n*i for i in range(n)], [(n+1)*j for j in range(n)]
    edges = set(local_certificate(x, y, rows, cols))
    levels = [[i*n+j for i, j in product(range(n), repeat=2) if i+j == d]
              for d in range(2*n-1)]
    # Complete bipartite edges between consecutive levels represent all
    # cross-level comparisons by transitivity. They are free in the claim,
    # not advertised as an O(n^2) materialization in this toy checker.
    for first, second in zip(levels, levels[1:]):
        edges.update(product(first, second))
    return sorted(edges)


def diagonal_extensions(n, rows, cols):
    """Exact factorial count for the strengthened certificate on the witness."""
    counts = [Counter() for _ in range(2*n-1)]
    for p, (lo, hi) in enumerate(zip(rows, rows[1:])):
        for q, (left, right) in enumerate(zip(cols, cols[1:])):
            for i, j in product(range(lo, hi), range(left, right)):
                counts[i+j][p, q] += 1
    ways = 1
    for level in counts:
        numerator = factorial(sum(level.values()))
        denominator = prod(factorial(k) for k in level.values())
        assert numerator % denominator == 0
        ways *= numerator // denominator
    return ways, counts


def compact_diagonal_certificate(n, rows, cols):
    """Two boundary vertices per diagonal encode separation in O(n^2) edges."""
    edges = local_certificate([n*i for i in range(n)], [(n+1)*j for j in range(n)], rows, cols)
    for d in range(2*n-1):
        start, end = n*n+2*d, n*n+2*d+1
        for i in range(max(0, d-n+1), min(n-1, d)+1):
            v = i*n+d-i
            edges.extend(((start, v), (v, end)))
        if d:
            edges.append((start-1, start))
    return n*n+2*(2*n-1), edges


def tile_layer_extensions(n, b):
    """Universal lower count from interleaving tiles on coarse diagonals."""
    if n % b:
        raise ValueError('equal-size tiling requires b to divide n')
    m, size = n//b, b*b
    return prod(factorial(k*size)//factorial(size)**k
                for k in list(range(1, m+1))+list(range(m-1, 0, -1)))


def verify():
    checks = 0
    for n in range(1, 5):
        axes = list(combinations_with_replacement((-1, 0, 2), n))
        cuts = list(partitions(n))
        for x, y, rows, cols in product(axes, axes, cuts, cuts):
            edges = local_certificate(x, y, rows, cols)
            assert dag_height(n*n, edges) <= tile_height_bound(n, rows, cols)
            assert len(edges) <= 2*n*(n-1)+n*n-(len(rows)-1)*(len(cols)-1)
            checks += 1
    exact = []
    for n in range(1, 5):
        for b in range(1, n+1):
            cuts = uniform_cuts(n, b)
            formula, _ = diagonal_extensions(n, cuts, cuts)
            graph_count = exact_extensions(n*n, diagonal_certificate(n, cuts, cuts))
            assert formula == graph_count
            compact_size, compact_edges = compact_diagonal_certificate(n, cuts, cuts)
            assert exact_extensions(compact_size, compact_edges) == formula
            x, y = [n*i for i in range(n)], [(n+1)*j for j in range(n)]
            assert sorted((x[i]+y[j], i, j) for i, j in product(range(n), repeat=2)) == [
                (x[i]+y[j], i, j) for d in range(2*n-1) for j in range(n)
                for i in (d-j,) if 0 <= i < n]
            local = exact_extensions(n*n, local_certificate(x, y, cuts, cuts))
            assert local >= formula
            if n % b == 0:
                assert local >= tile_layer_extensions(n, b)
            exact.append(dict(n=n, b=b, local_extensions=local,
                              with_free_diagonal_separation=graph_count))
    diagnostics = []
    for n in (16, 32, 64, 128):
        for b in (1, 2, 4, 8, n):
            cuts = uniform_cuts(n, b)
            ways, levels = diagonal_extensions(n, cuts, cuts)
            assert all(max(level.values()) <= b and len(level) <= 2*(n//b)-1
                       for level in levels)
            edges = local_certificate([n*i for i in range(n)], [(n+1)*j for j in range(n)], cuts, cuts)
            bound = (2*(n//b)-1)*b*b
            assert tile_height_bound(n, cuts, cuts) == bound
            diagnostics.append(dict(n=n, b=b, tile_count=(n//b)**2,
                                    dag_height=dag_height(n*n, edges), height_upper=bound,
                                    log2_extensions_lower_floor=ways.bit_length()-1,
                                    log2_tile_layer_lower_floor=tile_layer_extensions(n, b).bit_length()-1,
                                    interpretation='exact extension count of strengthened abstract DAG'))
    # A nonuniform partition, unequal blocks, tied values and extreme scales.
    special = [([0, 0, 0, 0, 0], [0, 0, 0, 0, 0]),
               ([0, 1, 3, 9, 27], [0, 2, 6, 18, 54]),
               ([Fraction(i, 10**80) for i in range(5)], [10**90*i for i in range(5)])]
    for x, y in special:
        rows, cols = [0, 1, 4, 5], [0, 2, 5]
        assert dag_height(25, local_certificate(x, y, rows, cols)) <= tile_height_bound(5, rows, cols)
    return dict(exhaustive_local_graph_checks=checks, exact_extension_checks=exact,
                additional_nonuniform_cases=len(special), diagnostics=diagnostics,
                construction_is_verification_only=True, arbitrary_sorting_lower_bound=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.parse_args()
    print(json.dumps(dict(verification=verify()), indent=2))
