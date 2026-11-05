"""Supplied bounded rank-two axes: exact quadratic labelled X+Y sorting.

Y_i=A_i+alpha*B_i, with two supplied integer coordinate arrays in [0,n**p]
and alpha in [0,1]. B need not be a permutation or a progression.
The note sumset-lattice-drift.md, Section 8, gives the proof and the separate
conditional discovery reduction. This module supplies no relation oracle.
Exact arithmetic over Q(sqrt(2)); bit costs are separate from RAM costs.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
import random

from .sumset_lattice import _run_exact, _quotient, _digits, _add_digits, _stable_radix
from .sumset_quadratic_axis import Q2, SQRT2, _increment, _interval_sign
from .sumset_runs import _sort


def approximate(alpha, limit, counters):
    """Last continued-fraction convergent with denominator <= limit.

    Only capped partial-quotient searches are performed. Return a,q,delta
    with 1<=q<=limit and |delta|<=1/(q*limit); no unbounded real floor.
    """
    alpha = Q2.coerce(alpha)
    if not isinstance(limit, int) or limit < 1 or not 0 <= alpha <= 1:
        raise ValueError('alpha in [0,1] and a positive integer limit required')
    value = alpha
    pm2, pm1, qm2, qm1 = 0, 1, 1, 0
    while True:
        cap = (limit-qm2)//qm1 if qm1 else 1
        counters['cf_cap_comparisons'] += 1
        if value >= cap+1:
            assert qm1 > 0
            return pm1, qm1, alpha-Fraction(pm1, qm1)
        digit = _quotient(value, 1, cap+1, counters, 'cf_digit')
        p, q = digit*pm1+pm2, digit*qm1+qm2
        counters['cf_steps'] += 1
        counters['cf_arithmetic'] += 5
        residual = value-digit
        if residual == 0:
            return p, q, Q2()
        value = Q2(1)/residual
        pm2, pm1, qm2, qm1 = pm1, p, qm1, q


def run(x, a, b, alpha, max_power=2):
    """Sort all labelled sums with supplied bounded rank-two coordinates."""
    n = len(x)
    if not n or len(a) != n or len(b) != n:
        raise ValueError('equal nonempty inputs required')
    if not isinstance(max_power, int) or max_power < 1:
        raise ValueError('positive fixed integer exponent required')
    bound = n**max_power
    if any(not isinstance(v, int) or not 0 <= v <= bound for v in list(a)+list(b)):
        raise ValueError('integer coordinates must lie in [0,n**max_power]')
    alpha = Q2.coerce(alpha)
    if not 0 <= alpha <= 1:
        raise ValueError('alpha must lie in [0,1]')
    c = Counter()
    x = _sort([Q2.coerce(v) for v in x], c, 'axis')
    y = [aa+alpha*bb for aa, bb in zip(a, b)]
    ordered_y = _sort([(v, j) for j, v in enumerate(y)], c, 'axis')
    y_rank = [0]*n
    for rank, (_, j) in enumerate(ordered_y):
        y_rank[j] = rank
    if n == 1:
        return [(x[0]+y[0], 0, 0)], dict(n=1, output_writes=1, **c)
    numerator, q, delta = approximate(alpha, 2*bound, c)
    d = Fraction(1, q)
    integers = [q*aa+numerator*bb for aa, bb in zip(a, b)]
    low, high = min(integers), max(integers)
    integers = [v-low for v in integers]
    span = high-low
    error_low = delta*(max(b) if delta < 0 else min(b))
    errors = _sort([(delta*bb-error_low, j) for j, bb in enumerate(b)], c, 'error')
    digit_count = 2*max_power+4
    powers = [n**k for k in range(digit_count)]
    y_digits = [_digits(v, n, powers, c) for v in integers]
    separation = (span+1)*d
    row_digits, residues, cluster = [None]*n, [], [0]*n
    start, cid = 0, 0
    for end in range(1, n+1):
        if end < n:
            c['cluster_comparisons'] += 1
            if x[end]-x[end-1] < separation:
                continue
        size, origin = end-start, x[start]
        for i in range(start, end):
            offset = x[i]-origin
            quotient = _quotient(offset, d, size*(span+1), c, 'outer_quotient')
            row_digits[i] = _digits(quotient, n, powers, c)
            residues.append((offset-quotient*d, i))
            cluster[i] = cid
            c['outer_residue_arithmetic'] += 3
        start, cid = end, cid+1
    c['clusters'] = cid
    residues = _sort(residues, c, 'outer_residue')
    # ONE global lattice call, even when X has n separate outer clusters.
    # Calling a padded n-by-n sorter once per outer cluster would be cubic.
    inner, inner_counts = _run_exact([v for v, _ in residues],
                                     [v for v, _ in errors],
                                     -delta if delta < 0 else delta, max_power)
    assert inner is not None and inner_counts['accepted']
    for key, value in inner_counts.items():
        if isinstance(value, int) and not isinstance(value, bool):
            c['inner_'+key] += value
    bins = [[], []]
    for value, ri, ej in inner:
        carry = int(value >= d)
        bins[carry].append((value-carry*d, residues[ri][1], errors[ej][1], carry))
        c['normalization_comparisons'] += 1
        c['normalization_writes'] += 1
    pos, records, previous, rank = [0, 0], [], None, -1
    rank_digits = [0, 0]
    while pos[0] < len(bins[0]) or pos[1] < len(bins[1]):
        if pos[0] < len(bins[0]) and pos[1] < len(bins[1]):
            take = int(bins[1][pos[1]][0] < bins[0][pos[0]][0])
            c['normalization_merge_comparisons'] += 1
        else:
            take = int(pos[0] == len(bins[0]))
        remainder, i, j, carry = bins[take][pos[take]]
        pos[take] += 1
        if previous is None or remainder != previous:
            if rank >= 0:
                rank_digits = _increment(rank_digits, n, c)
            previous, rank = remainder, rank+1
        digits = _add_digits(row_digits[i], y_digits[j], n, c)
        if carry:
            digits = _increment(digits, n, c)
        records.append(([y_rank[j], i]+rank_digits+digits+[cluster[i]], i, j))
        c['record_writes'] += 1
    answer = [(x[i]+y[j], i, y_rank[j])
              for _, i, j in _stable_radix(records, n, digit_count+5, c)]
    c['output_writes'] = len(answer)
    c['sum_evaluations'] = len(answer)
    return answer, dict(n=n, max_power=max_power, approximation_a=numerator,
                        approximation_q=q, delta=str(delta), key_digits=digit_count+5,
                        **c)


def _check(x, a, b, alpha, power=2):
    result, c = run(x, a, b, alpha, power)
    sx = sorted(Q2.coerce(v) for v in x)
    sy = sorted(aa+Q2.coerce(alpha)*bb for aa, bb in zip(a, b))
    expected = sorted((xx+yy, i, j) for i, xx in enumerate(sx) for j, yy in enumerate(sy))
    assert result == expected
    for left, right in zip(result, result[1:]):
        sign = _interval_sign(right[0]-left[0])
        assert sign > 0 or sign == 0 and left[1:] < right[1:]
    n = len(x)
    if n > 1:
        assert c['inner_output_writes'] == c['output_writes'] == n*n
        assert c['radix_scatter_writes'] == c['key_digits']*n*n
        assert c['count_initializations'] == c['key_digits']*n
        assert c['cf_steps'] <= 2*(2*n**power).bit_length()+2
    return c


def verify():
    rng = random.Random(1819)
    approximation = full = 0
    alphas = (0, 1, Fraction(1, 3), SQRT2-1, 2-SQRT2,
              Fraction(1, 10**100), 1-Fraction(1, 10**100))
    for limit in list(range(1, 70))+[10**6, 10**12]:
        for alpha in alphas:
            c = Counter()
            a, q, delta = approximate(alpha, limit, c)
            assert 1 <= q <= limit and 0 <= a <= q
            assert -Fraction(1, q*limit) <= delta <= Fraction(1, q*limit)
            assert Q2.coerce(alpha) == Fraction(a, q)+delta
            assert c['cf_steps'] <= 2*limit.bit_length()+2
            approximation += 1
    for n in range(1, 23):
        for alpha in alphas:
            a, b = ([rng.randrange(n*n+1) for _ in range(n)] for _ in range(2))
            x = [Q2(Fraction(rng.randrange(-n*n, n*n+1), 7),
                    Fraction(rng.randrange(-n, n+1), 13)) for _ in range(n)]
            for xx in (x, [10**50*i for i in range(n)], [0]*n,
                       [-aa-Q2.coerce(alpha)*bb for aa, bb in zip(a, b)]):
                _check(xx, a, b, alpha)
                full += 1
    for n in (2, 7, 19):
        _check([0]*n, [n**3]*n, [n**3]*n, SQRT2-1, 3)
        full += 1
    return dict(exact_full_sorts=full, continued_fraction_checks=approximation,
                independent_order_oracle='rational sqrt(2) interval comparison',
                supplied_coordinates_only=True)


def experiment():
    rows = []
    for n in (16, 32, 64):
        rng = random.Random(2000+n)
        a, b = ([rng.randrange(n*n+1) for _ in range(n)] for _ in range(2))
        for family, x in [('mixed', [Fraction(i*i, 13) for i in range(n)]),
                          ('n_outer_clusters', [10**50*i for i in range(n)])]:
            rows.append(dict(family=family, **_check(x, a, b, SQRT2-1)))
    return dict(rows=rows, timings_recorded=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
