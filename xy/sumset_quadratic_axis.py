"""Quadratic-time sorting of arbitrary X plus supplied A_j + alpha*j.

Status: proved restricted construction, exact implementation; priority unknown.

THEOREM. Fix an integer p>=1. Given n arbitrary exact real X_i, supplied
integers 0<=A_j<=n^p, and a real 0<=alpha<=2, the n^2 decorated sums with
Y_j=A_j+alpha*j can be sorted deterministically in O_p(n^2) time and space.
The model has unit-cost exact real arithmetic/comparisons and array access
by bounded integer indices. No real-floor operation is assumed. The bounds
on A and alpha are input promises checked here, not a discovery oracle.
The implementation accepts rational numbers and Q(sqrt(2)); the proof does
not restrict the arbitrary real X or alpha to that field. Bit complexity
of exact rational/algebraic operations is separate.

1. An approximation computed with charged searches.
For m=0,...,n find z_m=floor(m*alpha) by binary search on integers 0,...,2n.
Sort f_m=m*alpha-z_m. Some adjacent pair has gap at most 1/n: there are n
gaps and their total is less than 1. Let their original indices be u<v,
q=v-u, a=z_v-z_u. Then 1<=q<=n, 0<=a<=2n and

    delta=alpha-a/q,     |delta| <= 1/(q*n).

This takes O(n log(n+1)) comparisons/arithmetic, even at exact rational
collisions. We do not assume a continued-fraction or approximation oracle.

2. Bounded integer part plus one small arithmetic progression.
Put d=1/q, B_j=q*A_j+a*j, B_min=min B, L=max B-B_min, and
e_min=min(0,delta*(n-1)). Then

    Y_j = B_min*d+e_min + (B_j-B_min)*d + e_j,
    e_j = delta*j-e_min,                 0<=e_j<d.

The strict inequality holds because (n-1)|delta|<d. The e_j form an exact
arithmetic progression, possibly decreasing or constant. No approximation
error is discarded. Also L<=n^(p+1)+2n^2.

3. Unbounded X causes no large integer keys.
Sort X and split at gaps >=(L+1)d. Output ranges of consecutive clusters
are strictly separated because span(Y)<(L+1)d. In a cluster of s rows and
origin o, bounded binary search finds

    X_i-o = Q_i*d+r_i,   0<=r_i<d,   0<=Q_i<s(L+1).

This costs O_p(n log(n+1)) across all rows, regardless of the absolute
magnitudes or mutual separations in X. Precompute base-n digits of the
O(n) Q_i and B_j-B_min by bounded integer searches.

4. Sorting the errors, including normalization and ties.
The existing progression_stream sorts all t_ij=r_i+e_j for one cluster in
O(sn+s log(sn+1)) time. Its internal tie convention need not match ours.
Each t is in [0,2d); partition the sorted stream into t<d and t>=d, and
subtract d in the latter list. The two lists remain numerically sorted.
Merge them in O(sn), giving every distinct normalized remainder a rank R
in {0,...,sn-1}. Keep c_ij=0 or 1 recording which list the record used.

    X_i+Y_j = o+B_min*d+e_min + K_ij*d + f_ij,
    K_ij = Q_i+B_j-B_min+c_ij,          0<=f_ij<d.

So full decorated order is (K_ij,R_ij,i,rank_Y(j)), with ranks taken in
sorted X and sorted Y. R has two base-n digits; i and rank_Y(j) have one
each. K<=s(L+1)<n^(p+4) for n>=2, so p+4 digits suffice. Make K's digits
by constant-length digit addition and one carry, never by a search per
output. Assign R's digits by a two-digit counter during the merge.
Stable LSD radix sort these p+8 digits. This also fixes all numeric ties,
including collisions involving different rows or different error bins.

Each cluster has sn records. A radix pass costs O(sn+n); summed over at
most n clusters this is O(n^2). The progression costs sum to O(n^2+n log n).
All other work is O_p(n log n) or O_p(n^2), proving the total bound.
One must charge the radix/digit work as well as key comparisons. There is
no claim of a faster Python implementation than a built-in general sort.

Taking A_j=j^2 and alpha=sqrt(2) resolves the proposed test family despite
its linear chord overlap, lack of a one-dimensional affine integer lattice,
and lack of a three-term arithmetic subsequence. Arbitrary Y need not have
this representation with a fixed polynomial bound. This is no general
X+Y algorithm, and novelty of the restricted reduction is unestablished.

Ingredients are elementary pigeonhole approximation, the repository's
arithmetic-progression sorter, and classical stable counting/radix sorting:
https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-spring-2020/cda4cc0c0e626bfbd30bc15fb78c3994_MIT6_006S20_r05.pdf

Run: python3 -m xy.sumset_quadratic_axis --verify
"""
import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import total_ordering
from itertools import combinations_with_replacement
import json
from math import isqrt
import random

from .sumset_lattice import _add_digits, _digits, _quotient, _stable_radix
from .sumset_one_progression import progression_stream
from .sumset_runs import _sort


@total_ordering
@dataclass(frozen=True, eq=False)
class Q2:
    """Exact a+b*sqrt(2); comparisons use rational signs and squaring."""
    a: Fraction = Fraction(0)
    b: Fraction = Fraction(0)

    def __post_init__(self):
        if not isinstance(self.a, (int, Fraction)) or not isinstance(self.b, (int, Fraction)):
            raise TypeError('Q2 coefficients must be integers or Fractions')
        object.__setattr__(self, 'a', Fraction(self.a))
        object.__setattr__(self, 'b', Fraction(self.b))

    @staticmethod
    def coerce(value):
        if isinstance(value, Q2):
            return value
        if isinstance(value, (int, Fraction)):
            return Q2(value)
        raise TypeError('use exact integers, Fractions or Q2')

    def __add__(self, other):
        other = self.coerce(other)
        return Q2(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q2(-self.a, -self.b)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        return Q2(self.a*other.a + 2*self.b*other.b,
                  self.a*other.b + self.b*other.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        norm = other.a*other.a - 2*other.b*other.b
        if norm == 0:
            raise ZeroDivisionError
        return self * Q2(other.a/norm, -other.b/norm)

    def __eq__(self, other):
        if not isinstance(other, (Q2, int, Fraction)):
            return NotImplemented
        other = self.coerce(other)
        return self.a == other.a and self.b == other.b

    def __hash__(self):
        # Preserve equality with Python rationals, which are allowed operands.
        return hash(self.a) if self.b == 0 else hash((self.a, self.b))

    def __lt__(self, other):
        difference = self - other
        a, b = difference.a, difference.b
        if b == 0:
            return a < 0
        if a == 0:
            return b < 0
        if a > 0 and b > 0:
            return False
        if a < 0 and b < 0:
            return True
        return a*a < 2*b*b if a > 0 else a*a > 2*b*b

    def __str__(self):
        return str(self.a) if self.b == 0 else f'({self.a})+({self.b})*sqrt(2)'


SQRT2 = Q2(0, 1)


def _approximate(alpha, n, c):
    points = []
    for m in range(n + 1):
        value = alpha * m
        z = _quotient(value, 1, 2*n + 1, c, 'approximation')
        points.append((value-z, m, z))
        c['approximation_arithmetic'] += 2
    points = _sort(points, c, 'approximation_order')
    best, pair = None, None
    for left, right in zip(points, points[1:]):
        gap = right[0]-left[0]
        c['approximation_arithmetic'] += 1
        c['approximation_gap_comparisons'] += 1
        if best is None or gap < best:
            best, pair = gap, (left, right)
    left, right = pair
    if left[1] > right[1]:
        left, right = right, left
    q, a = right[1]-left[1], right[2]-left[2]
    delta = alpha-Fraction(a, q)
    c['approximation_arithmetic'] += 3
    return a, q, delta


def _increment(digits, base, c):
    """One carry into an already bounded, constant-length integer key."""
    out, carry = [], 1
    for value in digits:
        value += carry
        carry = int(value >= base)
        out.append(value-carry*base)
        c['correction_digit_steps'] += 1
    assert carry == 0
    return out


def run(x, coefficients=None, alpha=SQRT2, max_power=2):
    """Return sums decorated by sorted-axis indices, plus operation counters.

    coefficients supplies A_j. With None, A_j=j^2 (requires max_power>=2).
    No general recognition algorithm for this representation is implied.
    """
    if not x:
        raise ValueError('nonempty X required')
    n = len(x)
    if not isinstance(max_power, int) or max_power < 1:
        raise ValueError('max_power must be a fixed positive integer')
    coefficients = list(coefficients) if coefficients is not None else [j*j for j in range(n)]
    if len(coefficients) != n or any(not isinstance(a, int) or not 0 <= a <= n**max_power
                                     for a in coefficients):
        raise ValueError('supply n integer offsets between 0 and n**max_power')
    alpha = Q2.coerce(alpha)
    if not 0 <= alpha <= 2:
        raise ValueError('alpha must lie in [0,2]')
    c = Counter()
    x = _sort([Q2.coerce(v) for v in x], c, 'axis')
    y = [a+alpha*j for j, a in enumerate(coefficients)]
    c['input_arithmetic'] += 2*n
    ordered_y = _sort([(value, j) for j, value in enumerate(y)], c, 'axis')
    y_rank = [0]*n
    for rank, (_, j) in enumerate(ordered_y):
        y_rank[j] = rank
    if n == 1:
        return [(x[0]+y[0], 0, 0)], dict(n=n, output_writes=1, **c)
    a, q, delta = _approximate(alpha, n, c)
    d = Fraction(1, q)
    coordinates = [q*v+a*j for j, v in enumerate(coefficients)]
    low, high = coordinates[0], coordinates[0]
    for value in coordinates[1:]:
        low, high = min(low, value), max(high, value)
        c['coordinate_comparisons'] += 2
    coordinates = [value-low for value in coordinates]
    span = high-low
    digit_count = max_power+4
    powers = [n**k for k in range(digit_count)]
    y_digits = [_digits(value, n, powers, c) for value in coordinates]
    minimum_error = delta*(n-1) if delta < 0 else Q2()
    piece = [(delta*j-minimum_error, j) for j in range(n)]
    if delta < 0:
        piece.reverse()
    step = -delta if delta < 0 else delta
    c['input_arithmetic'] += 5*n
    answer, start = [], 0
    separation = (span+1)*d
    for end in range(1, n+1):
        if end < n:
            c['cluster_comparisons'] += 1
            c['cluster_subtractions'] += 1
            if x[end]-x[end-1] < separation:
                continue
        c['clusters'] += 1
        size, origin = end-start, x[start]
        residues, quotient_digits = [], []
        for i in range(start, end):
            offset = x[i]-origin
            quotient = _quotient(offset, d, size*(span+1), c, 'outer_quotient')
            residues.append((offset-quotient*d, i))
            quotient_digits.append(_digits(quotient, n, powers, c))
            c['outer_residue_arithmetic'] += 3
        residues = _sort(residues, c, 'outer_residue')
        bins = [[], []]
        pc = Counter()
        for value, local, j in progression_stream([r for r, _ in residues], piece, step, pc):
            carry = int(value >= d)
            bins[carry].append((value-carry*d, residues[local][1], j, carry))
            c['normalization_comparisons'] += 1
            c['normalization_arithmetic'] += 2
            c['normalization_writes'] += 1
        for name, value in pc.items():
            c['ap_'+name] += value
        c['max_normalization_bins'] = max(c['max_normalization_bins'], sum(bool(b) for b in bins))
        positions, records = [0, 0], []
        previous, rank_digits, rank = None, [0, 0], -1
        while positions[0] < len(bins[0]) or positions[1] < len(bins[1]):
            if positions[0] < len(bins[0]) and positions[1] < len(bins[1]):
                c['normalization_merge_comparisons'] += 1
                take = int(bins[1][positions[1]][0] < bins[0][positions[0]][0])
            else:
                take = int(positions[0] == len(bins[0]))
            remainder, i, j, carry = bins[take][positions[take]]
            positions[take] += 1
            c['remainder_equality_checks'] += 1
            if previous is None or remainder != previous:
                if rank >= 0:
                    rank_digits = _increment(rank_digits, n, c)
                rank += 1
                previous = remainder
            digits = _add_digits(quotient_digits[i-start], y_digits[j], n, c)
            if carry:
                digits = _increment(digits, n, c)
            # Least significant fields first: column, row, fraction rank, integer part.
            records.append(([y_rank[j], i]+rank_digits+digits, i, j))
            c['record_writes'] += 1
            c['key_digit_writes'] += digit_count+4
        for _, i, j in _stable_radix(records, n, digit_count+4, c):
            answer.append((x[i]+y[j], i, y_rank[j]))
            c['sum_evaluations'] += 1
            c['output_writes'] += 1
        start = end
    c['total_value_comparisons'] = sum(value for name, value in c.items()
                                     if (name.endswith(('_comparisons', '_probes', '_checks'))
                                         and not name.startswith(('digit_', 'coordinate_'))))
    return answer, dict(n=n, max_power=max_power, alpha=str(alpha), approximation_a=a,
                        approximation_q=q, delta=str(delta), integer_span=span,
                        key_digits=digit_count+4, **c)


def _interval_sign(value):
    """Independent rational enclosure of sqrt(2), using integer square root.

    Verification only. Unlike Q2.__lt__, it never squares the input's
    coefficients or chooses a branch based on their relative magnitudes.
    """
    value = Q2.coerce(value)
    if value.a == value.b == 0:
        return 0
    bits = 8
    while True:
        scale = 1 << bits
        root = isqrt(2*scale*scale)
        left, right = Fraction(root, scale), Fraction(root+1, scale)
        if value.b < 0:
            left, right = right, left
        low, high = value.a+value.b*left, value.a+value.b*right
        if low > 0:
            return 1
        if high < 0:
            return -1
        bits *= 2


def _check(x, coefficients=None, alpha=SQRT2, power=2):
    answer, counts = run(x, coefficients, alpha, power)
    n = len(x)
    coefficients = coefficients if coefficients is not None else [j*j for j in range(n)]
    sx = sorted(Q2.coerce(v) for v in x)
    sy = sorted(a+Q2.coerce(alpha)*j for j, a in enumerate(coefficients))
    expected = sorted((a+b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy))
    assert answer == expected
    # Independent numeric comparator and coverage, including exact ties.
    assert sorted((i, j) for _, i, j in answer) == [(i, j) for i in range(n) for j in range(n)]
    for left, right in zip(answer, answer[1:]):
        sign = _interval_sign(right[0]-left[0])
        assert sign > 0 or sign == 0 and left[1:] < right[1:]
    if n > 1:
        assert counts['output_writes'] == counts['ap_stream_entries'] == n*n
        assert counts['radix_scatter_writes'] == counts['key_digits']*n*n
        assert counts['count_initializations'] <= counts['key_digits']*n*n
        assert counts.get('ap_levels_visited', 0) <= n*n
        assert counts['max_normalization_bins'] <= 2
        a, q = counts['approximation_a'], counts['approximation_q']
        delta = Q2.coerce(alpha)-Fraction(a, q)
        assert 1 <= q <= n and 0 <= a <= 2*n
        assert -Fraction(1, q*n) <= delta <= Fraction(1, q*n)
    return counts


def verify():
    algebra = full = approximation = 0
    rng = random.Random(1815)
    for _ in range(1200):
        a = Q2(Fraction(rng.randrange(-100, 101), rng.randrange(1, 10)),
               Fraction(rng.randrange(-100, 101), rng.randrange(1, 10)))
        b = Q2(Fraction(rng.randrange(-100, 101), rng.randrange(1, 10)),
               Fraction(rng.randrange(-100, 101), rng.randrange(1, 10)))
        assert (a > b)-(a < b) == _interval_sign(a-b)
        assert (a+b)-b == a
        if b != 0:
            assert (a/b)*b == a
        algebra += 1
    # Near cancellation beyond floating-point precision, both Pell signs.
    a, b = 1, 1
    for _ in range(90):
        value = Q2(a, -b)
        assert (value > 0)-(value < 0) == _interval_sign(value)
        a, b = a+2*b, a+b
        algebra += 1
    alphas = (0, Fraction(1, 10**80), Fraction(1, 7), 1, SQRT2,
              2-Fraction(1, 10**80), 2,
              Q2(Fraction(1, 10**50), 1), Q2(Fraction(-1, 10**50), 1))
    for n in range(2, 65):
        for alpha in alphas:
            a, q, delta = _approximate(Q2.coerce(alpha), n, Counter())
            assert 1 <= q <= n and -Fraction(1, q*n) <= delta <= Fraction(1, q*n)
            assert 0 <= a <= 2*n
            approximation += 1
    alphabet = (Q2(-7), Q2(), Q2(Fraction(1, 3)), Q2(0, 1), Q2(10**30))
    for n in range(1, 6):
        for x in combinations_with_replacement(alphabet, n):
            _check(list(x)[::-1])
            full += 1
    signed_errors = set()
    for n in range(2, 25):
        for alpha in alphas:
            offsets = [rng.randrange(n*n+1) for _ in range(n)]
            x = [Q2(Fraction(rng.randrange(-n*n, n*n), 13),
                    Fraction(rng.randrange(-n, n), 7)) for _ in range(n)]
            counts = _check(x, offsets, alpha)
            signed_errors.add(_interval_sign(Q2.coerce(alpha)-Fraction(
                counts['approximation_a'], counts['approximation_q'])))
            full += 1
        families = [
            [-(j*j+SQRT2*j) for j in range(n)],  # n exact equal sums at zero
            [Q2(10**60*i, Fraction(i, 10**40)) for i in range(n)],
            [Q2(Fraction(i, 10**60)) for i in range(n)],
            [SQRT2*(i % 3) for i in range(n)],
        ]
        for x in families:
            _check(x)
            full += 1
        _check([0]*n, [n**3-j**3 for j in range(n)], SQRT2, 3)
        full += 1
        _check([Q2(Fraction(i, n+1)) for i in range(n)], [0]*n, 0)
        full += 1
    assert signed_errors == {-1, 0, 1}
    rejected = 0
    for args in (([],), ([1, 2], [0]), ([1, 2], [-1, 0]),
                 ([1, 2], [0, 5]), ([1, 2], None, 3),
                 ([1.0, 2],), ([1, 2], None, 1.4),
                 ([1, 2], None, SQRT2, 0)):
        try:
            run(*args)
        except (ValueError, TypeError):
            rejected += 1
        else:
            raise AssertionError('invalid input accepted')
    return dict(exact_full_sort_checks=full, independent_algebra_checks=algebra,
                approximation_checks=approximation, invalid_inputs_rejected=rejected,
                approximation_error_signs=sorted(signed_errors),
                independent_order_oracle='rational sqrt(2) enclosure via integer square root')


def experiment():
    rng, rows = random.Random(1816), []
    for n in (16, 32, 64, 128):
        families = {
            'irregular_x': [Fraction(rng.randrange(-n*n, n*n), 13) for _ in range(n)],
            'former_dense_obstruction': [(n-1)*i+Fraction(i*i, 8*n*n) for i in range(n)],
            'many_equal_sums': [-(j*j+SQRT2*j) for j in range(n)],
            'huge_separated_x': [Q2(10**60*i, Fraction(i, 7)) for i in range(n)],
        }
        for name, x in families.items():
            counts = _check(x)
            rows.append(dict(family=name, **counts))
    return dict(seed=1816, timings_recorded=False,
                arithmetic='exact Q(sqrt(2)); bit costs are not constant', rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run exact checks (also the default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
