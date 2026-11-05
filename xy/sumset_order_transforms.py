"""Exact checks for joint order transformations; no general fast transformer.

The note sumset-order-transformations.md proves a fixed-rank coordinate
obstruction and an exponential-range integer-realization bound. Vertex
enumeration below is verification-only and first sorts the original sums;
it must never be reported as a preprocessing speedup. The witness sorter
shows that the obstruction is about representations, not sorting hardness.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import json
from math import factorial, prod
import random

from .sumset_quadratic_axis import Q2, SQRT2


def witness(n):
    if not isinstance(n, int) or n < 2:
        raise ValueError('n>=2 required')
    x = [Q2(0)]+[Q2(3**(i-1)) for i in range(1, n)]
    return x, [SQRT2*v for v in x]


def witness_shell_order(n):
    """Quadratic explicit sorting of the obstruction family, checking only."""
    x, y = witness(n)
    out = [(x[0]+y[0], 0, 0)]
    comparisons = 0
    for k in range(1, n):
        assert min(x[k]+y[0], x[0]+y[k]) > x[k-1]+y[k-1]
        left = [(x[k]+y[j], k, j) for j in range(k+1)]
        right = [(x[i]+y[k], i, k) for i in range(k)]
        a = b = 0
        while a < len(left) and b < len(right):
            comparisons += 1
            if left[a] < right[b]:
                out.append(left[a])
                a += 1
            else:
                out.append(right[b])
                b += 1
        out.extend(left[a:])
        out.extend(right[b:])
    return out, dict(output_writes=len(out), merge_comparisons=comparisons)


def excluded_coordinate_bound(n, rank, span):
    """Exact sufficient certificate ruling out span for the witness order."""
    if rank < 1 or n < 2 or span < 1:
        raise ValueError('positive rank/span and n>=2 required')
    return 2**(n-1) > (2*(n-1)*span+1)**rank


def generator_bounds(n, power):
    """Necessary and sufficient generator-count bounds, not exact minima."""
    assert n >= 2 and power >= 1
    span = n**power
    lower = 0
    count = 1
    while count < 2**(n-1):
        count *= 2*(n-1)*span+1
        lower += 1
    upper = 0
    capacity = 1
    while capacity <= 5**(n-1):
        capacity *= span+1
        upper += 1
    assert lower <= upper
    return dict(n=n, coordinate_power=power, necessary_generators_lower=lower,
                sufficient_generators_upper=upper)


def _solve(matrix, rhs):
    """Exact Gaussian elimination; return solution and integer determinant."""
    n = len(matrix)
    work = [[Fraction(v) for v in row]+[Fraction(b)] for row, b in zip(matrix, rhs)]
    det = Fraction(1)
    for col in range(n):
        pivot = next((i for i in range(col, n) if work[i][col]), None)
        if pivot is None:
            return None
        if pivot != col:
            work[pivot], work[col] = work[col], work[pivot]
            det = -det
        value = work[col][col]
        det *= value
        work[col] = [v/value for v in work[col]]
        for i in range(n):
            if i != col:
                multiple = work[i][col]
                work[i] = [a-multiple*b for a, b in zip(work[i], work[col])]
    assert det.denominator == 1
    return [row[-1] for row in work], int(det)


def integer_realization_for_checking(x, y):
    """Enumerate a vertex of the ALREADY KNOWN sum-order cell, n<=3 only.

    Sorting and basis enumeration are intentionally exposed; this is not an
    implementation of a fast general-input transformation.
    """
    if not x or len(x) != len(y) or len(x) > 3:
        raise ValueError('verification enumeration requires equal axes, 1<=n<=3')
    x, y = sorted(map(Q2.coerce, x)), sorted(map(Q2.coerce, y))
    n = len(x)
    if n == 1:
        return [0], [0], dict(dimension=0, bases_tried=0, determinant=1)
    d = 2*n-2
    constraints = []
    # Nonnegative coordinates make the feasible polyhedron pointed.
    for i in range(d):
        constraints.append((tuple(int(j == i) for j in range(d)), 0))

    def vector(i, j):
        return tuple(int(i == k+1) if k < n-1 else int(j == k-(n-1)+1) for k in range(d))

    order = sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
    for (value, i, j), (next_value, k, ell) in zip(order, order[1:]):
        first, second = vector(i, j), vector(k, ell)
        row = tuple(b-a for a, b in zip(first, second))
        assert sum(v*v for v in row) <= 4
        if next_value == value:
            constraints.append((row, 0))
            constraints.append((tuple(-v for v in row), 0))
        else:
            constraints.append((row, 1))
    # Duplicate equations do not create new vertices.
    constraints = list(dict.fromkeys(constraints))
    tried = 0
    for basis in combinations(constraints, d):
        tried += 1
        solved = _solve([a for a, b in basis], [b for a, b in basis])
        if solved is None:
            continue
        z, det = solved
        if not all(sum(a*v for a, v in zip(row, z)) >= b for row, b in constraints):
            continue
        integral = [v*abs(det) for v in z]
        assert all(v.denominator == 1 and 0 <= v <= 5**(n-1) for v in integral)
        integral = list(map(int, integral))
        xx, yy = [0]+integral[:n-1], [0]+integral[n-1:]
        return xx, yy, dict(dimension=d, bases_tried=tried, determinant=det,
                            max_coordinate=max(integral), coordinate_bound=5**(n-1),
                            constraints=len(constraints))
    raise AssertionError('nonempty pointed order polyhedron had no vertex')


def order_signature(x, y):
    """Complete weak labelled sum order; equality classes are retained."""
    records = sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
    blocks = []
    last = None
    for value, i, j in records:
        if last is None or value != last:
            blocks.append([])
        blocks[-1].append((i, j))
        last = value
    return tuple(tuple(block) for block in blocks)


def local_dag(n):
    """Grid plus each immediate opposite-corner comparison, X_i=i,Y_j=sqrt(2)j."""
    edges = []
    for i in range(n):
        for j in range(n):
            if i+1 < n:
                edges.append(((i, j), (i+1, j)))
            if j+1 < n:
                edges.append(((i, j), (i, j+1)))
            if i+1 < n and j+1 < n:
                edges.append(((i+1, j), (i, j+1)))
    levels = Counter(i+2*j for i in range(n) for j in range(n))
    assert all(a[0]+2*a[1] < b[0]+2*b[1] for a, b in edges)
    extension_lower_bound = prod(factorial(k) for k in levels.values())
    return edges, levels, extension_lower_bound


def verify():
    rng = random.Random(1857)
    subset_checks = 0
    for rank, radius in product((1, 2, 3), (1, 2)):
        for _ in range(12):
            generators = [Q2(rng.randrange(-5, 6), rng.randrange(-5, 6)) for _ in range(rank)]
            choices = {}
            for point in product(range(-radius, radius+1), repeat=rank):
                value = sum((g*z for g, z in zip(generators, point)), Q2())
                if value > 0:
                    choices[(value.a, value.b)] = (value, point)
            sequence, total = [], Q2()
            for value, point in sorted(choices.values()):
                if value > total:
                    sequence.append((value, point))
                    total += value
            if not sequence:
                continue
            coordinate_sums, numeric_sums = set(), set()
            for mask in range(1 << len(sequence)):
                coordinate = tuple(sum(point[k] for j, (_, point) in enumerate(sequence) if mask >> j & 1)
                                   for k in range(rank))
                value = sum((value for j, (value, _) in enumerate(sequence) if mask >> j & 1), Q2())
                coordinate_sums.add(coordinate)
                numeric_sums.add((value.a, value.b))
            assert len(coordinate_sums) == len(numeric_sums) == 2**len(sequence)
            assert 2**len(sequence) <= (2*len(sequence)*radius+1)**rank
            subset_checks += 1
    witness_cases = []
    for n in (2, 3, 4, 8, 16, 32, 64, 128):
        x, y = witness(n)
        assert all(x[i+1]+y[0] > x[i]+y[i] and x[0]+y[i+1] > x[i]+y[i]
                   for i in range(1, n-1))
        assert all(x[i] > sum(x[1:i], Q2()) and y[i] > sum(y[1:i], Q2())
                   for i in range(1, n))
        values = [a+b for a in x for b in y]
        assert len({(v.a, v.b) for v in values}) == n*n
        actual, work = witness_shell_order(n)
        expected = sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
        assert actual == expected and work['merge_comparisons'] < n*n
        witness_cases.append(dict(n=n, **work))
    assert excluded_coordinate_bound(64, 2, 64**2)
    assert excluded_coordinate_bound(128, 2, 128**4)
    realizations = []
    grid = list(combinations_with_replacement(range(3), 2))
    cases = [([0], [1])] + [(a, b) for a in grid for b in grid]
    cases += [(sorted(rng.sample(range(-8, 9), 3)), sorted(rng.sample(range(-8, 9), 3)))
              for _ in range(30)]
    cases += [([0, 0, 0], [0, 0, 0]), ([0, 0, 1], [0, 2, 2]),
              ([0, 1, 10**80], [0, SQRT2, 10**80*SQRT2]),
              ([0, Fraction(1, 10**100), 1], [0, Fraction(1, 10**90), SQRT2])]
    for x, y in cases:
        x, y = sorted(map(Q2.coerce, x)), sorted(map(Q2.coerce, y))
        xx, yy, counts = integer_realization_for_checking(x, y)
        assert order_signature(x, y) == order_signature(xx, yy)
        # The same integer realization has bounded base-(n+1) coordinates.
        for value in xx+yy:
            base, remaining, digits = len(x)+1, value, []
            while remaining:
                remaining, digit = divmod(remaining, base)
                digits.append(digit)
            assert all(0 <= digit <= len(x) for digit in digits)
            assert sum(digit*base**k for k, digit in enumerate(digits)) == value
            if len(x) > 1:
                assert len(digits) <= generator_bounds(len(x), 1)['sufficient_generators_upper']
        realizations.append(counts)
    dag_rows = []
    for n in (2, 4, 8, 16, 32, 64, 128):
        edges, levels, ways = local_dag(n)
        assert all(levels[t] >= n//2 for t in range(n-1, 2*n-1))
        # Check numerical validity independently of the integer potential.
        assert all(Q2(a[0])+SQRT2*a[1] < Q2(b[0])+SQRT2*b[1] for a, b in edges)
        # floor(log2(ways)) uses an exact integer; no floating entropy estimate.
        dag_rows.append(dict(n=n, edges=len(edges), levels=len(levels),
                             log2_extensions_lower_floor=ways.bit_length()-1))
    return dict(subset_sum_injection_checks=subset_checks,
                strict_witness_cases=witness_cases, integer_realization_cases=len(realizations),
                max_vertex_bases_tried=max(r['bases_tried'] for r in realizations),
                max_small_realization_coordinate=max(r.get('max_coordinate', 0) for r in realizations),
                local_dag=dag_rows, universal_polynomial_span_fixed_rank_transform=False,
                generator_count_bounds=[generator_bounds(n, 2) for n in (8, 16, 32, 64, 128, 256, 1024, 4096)],
                general_quadratic_transform_found=False,
                vertex_enumeration_is_verification_only=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.parse_args()
    print(json.dumps(dict(verification=verify()), indent=2))
