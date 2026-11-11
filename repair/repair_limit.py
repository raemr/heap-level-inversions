"""Exploratory floating-point evaluation of the swap-distance limit.

The proof is in notes/repair-limit.md. Requires NumPy and SciPy for the LP;
CDFs use the standard-library Decimal with 80-digit working precision.
These are NOT certified numerical enclosures: LP and arithmetic error are
separate from the rigorous analytic height-tail bound.

Run: python3 repair_limit.py --verify --levels 0 1 2 3 4 5 6
"""
import argparse
from decimal import Decimal, localcontext
from functools import lru_cache
from itertools import combinations, permutations
import json


@lru_cache(None)
def cdf_at_quantile(s, t, cutoff=50):
    """Pr(sum_(j=s)^cutoff Exp(2^(j+1)-1) <= -log(1-2^-t))."""
    if t == 0:
        return Decimal(1)
    with localcontext() as ctx:
        ctx.prec = 80
        base = Decimal(1) - Decimal(2) ** (-t)
        rates = [(1 << (j + 1)) - 1 for j in range(s, cutoff + 1)]
        survival = Decimal(0)
        for rate in rates:
            coefficient = Decimal(1)
            for other in rates:
                if other != rate:
                    coefficient *= Decimal(other) / (other - rate)
            survival += coefficient * (base ** rate)
        value = Decimal(1) - survival
        assert -Decimal('1e-60') <= value <= 1 + Decimal('1e-60')
        return max(Decimal(0), min(Decimal(1), value))


def limiting_matrix(K, cutoff=50):
    """Retain heights 0,...,K; collapse all higher heights into one color."""
    with localcontext() as ctx:
        ctx.prec = 80
        q = K + 2
        p = [Decimal(2) ** (-s - 1) for s in range(K + 1)] + [Decimal(2) ** (-K - 1)]
        a = [[Decimal(0)] * q for _ in range(q)]
        for s in range(K + 1):
            for t in range(K + 1):
                a[s][t] = p[s] * (cdf_at_quantile(s, t, cutoff) - cdf_at_quantile(s, t + 1, cutoff))
            a[s][-1] = p[s] - sum(a[s])
        for t in range(K + 1):
            a[-1][t] = p[t] - sum(a[s][t] for s in range(K + 1))
        a[-1][-1] = p[-1] - sum(a[-1])
        assert min(min(row) for row in a) >= 0
        assert all(abs(sum(row) - ps) < Decimal('1e-65') for row, ps in zip(a, p))
        assert all(abs(sum(a[s][t] for s in range(q)) - p[t]) < Decimal('1e-65') for t in range(q))
        return [[float(v) for v in row] for row in a]


@lru_cache(None)
def cycle_lp(q):
    import numpy as np
    from scipy.sparse import coo_matrix
    edges = [(i, j) for i in range(q) for j in range(q) if i != j]
    index = {edge: i for i, edge in enumerate(edges)}
    costs, rows, columns = [], [], []
    for length in range(2, q + 1):
        for selected in combinations(range(q), length):
            for rest in permutations(selected[1:]):
                cycle = (selected[0],) + rest
                column = len(costs)
                costs.append(length - 1)
                for i in range(length):
                    rows.append(index[cycle[i], cycle[(i + 1) % length]])
                    columns.append(column)
    incidence = coo_matrix((np.ones(len(rows)), (rows, columns)),
                           shape=(len(edges), len(costs))).tocsc()
    return edges, np.asarray(costs), incidence


def fractional_cost(a):
    import numpy as np
    from scipy.optimize import linprog
    edges, costs, incidence = cycle_lp(len(a))
    rhs = np.array([a[i][j] for i, j in edges])
    result = linprog(costs, A_eq=incidence, b_eq=rhs, bounds=(0, None), method='highs',
                     options={'primal_feasibility_tolerance': 1e-9,
                              'dual_feasibility_tolerance': 1e-9})
    assert result.success, result.message
    residual = float(np.max(np.abs(incidence @ result.x - rhs)))
    assert residual < 1e-8
    return {'value': float(result.fun), 'max_lp_residual': residual,
            'cycle_variables': len(costs)}


def misplaced_limit(cutoff=50, height_cutoff=20):
    with localcontext() as ctx:
        ctx.prec = 80
        diagonal = sum(Decimal(2) ** (-s - 1) *
                       (cdf_at_quantile(s, s, cutoff) - cdf_at_quantile(s, s + 1, cutoff))
                       for s in range(height_cutoff + 1))
        return {'truncated_value': float(1 - diagonal),
                'omitted_diagonal_mass_bound': 2.0 ** (-height_cutoff - 1),
                'path_cdf_error_bound_per_retained_row_max': ((1 << (height_cutoff + 1)) - 1) * 2.0 ** (-cutoff),
                'certified': False}


def verify():
    # A two-cycle and a three-cycle have known optimum 1 and 2.
    assert abs(fractional_cost([[0, 1], [1, 0]])['value'] - 1) < 1e-10
    assert abs(fractional_cost([[0, 1, 0], [0, 0, 1], [1, 0, 0]])['value'] - 2) < 1e-10
    # At three active levels the LP is integral. Independently compare every
    # n=15 reachable matrix with the exact integer solver.
    from repair.arbitrary_swaps import perfect_words, matrix, distance_from_matrix
    matrices = {matrix(w) for w, weight in perfect_words(3)}
    for flat in matrices:
        a = [list(flat[4 * i:4 * (i + 1)]) for i in range(4)]
        assert abs(fractional_cost(a)['value'] - distance_from_matrix(flat)) < 1e-9
    # Finite-tree mixture identity: weighted CDF of completion times is Exp(1).
    for h in range(1, 9):
        n = (1 << (h + 1)) - 1
        for t in (1, 2, 3):
            mix = sum((1 << (h - s)) * float(cdf_at_quantile(s, t, h)) / n for s in range(h + 1))
            assert abs(mix - 2.0 ** (-t)) < 1e-13, (h, t, mix)
    # Larger cutoff agreement is a numerical diagnostic, not certification.
    for K in (0, 2, 4, 6):
        a, b = limiting_matrix(K, 45), limiting_matrix(K, 50)
        assert max(abs(x - y) for row, row2 in zip(a, b) for x, y in zip(row, row2)) < 1e-12
    return {'integer_matrices_checked': len(matrices),
            'finite_mixture_identity_heights': list(range(1, 9)),
            'path_cutoffs_compared': [45, 50]}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify', action='store_true')
    ap.add_argument('--levels', type=int, nargs='+', default=list(range(7)))
    args = ap.parse_args()
    rows = []
    checks = verify() if args.verify else None
    for K in args.levels:
        row = {'K': K, **fractional_cost(limiting_matrix(K)),
               'analytic_coarsening_bound': 2.0 ** (-K - 2),
               'certified': False}
        rows.append(row)
    print(json.dumps({'checks': checks, 'misplaced_limit': misplaced_limit(), 'swap_limit': rows}, indent=2))
