"""Bounded three-number integer relations via projected planar reduction.

Given T>=1, return a nonzero exact relation of infinity norm <=4T, or reject
only when none has infinity norm <=T. Uses field arithmetic/order, bounded
integer searches and charged multiword integer arithmetic; no real floor or
square roots. The proof and attribution to Bergman's planar reduction are
in notes/sumset-lattice-drift.md. Exact Q(sqrt(2)) is the default test field.
"""
import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import total_ordering
from itertools import product
from math import isqrt
import json
import random

from .sumset_quadratic_axis import Q2, SQRT2


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def _floor_bounded(value, cap, c):
    """Integer floor on a proved interval [-cap,cap]; binary search only."""
    assert -cap <= value <= cap
    lo, hi = -cap, cap+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        c['bounded_search_comparisons'] += 1
        if mid <= value:
            lo = mid
        else:
            hi = mid
    return lo


def _integer_real(value, coerce, c):
    """Convert a multiword integer by bitwise Horner evaluation.

    Only 0,1 are injected into real cells; no constant-time conversion of an
    unbounded integer is assumed. Integer bit operations are charged in the
    proof rather than treated as unit cost on arbitrarily long operands.
    """
    bits, sign = [], -1 if value < 0 else 1
    value = abs(value)
    while value:
        bits.append(value & 1)
        value >>= 1
    answer = coerce(0)
    for bit in reversed(bits):
        answer = 2*answer+bit
        c['integer_real_bits'] += 1
    return answer*sign


def _pair(u, v, cap, c):
    """Primitive pair relation with coefficients <=cap, or conclusive None."""
    if u == 0:
        return (1, 0)
    if v == 0:
        return (0, 1)
    au, av = -u if u < 0 else u, -v if v < 0 else v
    a, b = max(au, av), min(au, av)
    cutoff = a/cap
    while b != 0:
        if b < cutoff:
            return None
        q = _floor_bounded(a/b, cap, c)
        a, b = b, a-q*b
        c['pair_euclid_divisions'] += 1
    iu = _floor_bounded(au/a, cap, c)
    iv = _floor_bounded(av/a, cap, c)
    assert iu*a == au and iv*a == av
    return (iv*(1 if v > 0 else -1), -iu*(1 if u > 0 else -1))


def _integer_plane_reduce(first, second, c):
    """Two-dimensional integer LLL: first length <=sqrt(2)*shortest.

    This terminal routine uses integer arithmetic only. Its intermediate
    vector norms never increase; quotient bit lengths are bounded by the
    input basis bit length, and integer division's bit cost is not omitted.
    """
    first, second = list(first), list(second)
    while True:
        a = _dot(first, first)
        dot = _dot(first, second)
        q = (2*dot+a)//(2*a)
        second = [v-q*u for u, v in zip(first, second)]
        c['kernel_integer_reductions'] += 1
        c['max_kernel_integer_bits'] = max(c['max_kernel_integer_bits'],
                                           abs(q).bit_length(),
                                           *(abs(v).bit_length() for v in first+second))
        if 4*_dot(second, second) < 3*a:
            first, second = second, first
            c['kernel_integer_swaps'] += 1
        else:
            return tuple(first)


def bounded_relation(values, bound, *, coerce=Q2.coerce, check_invariants=False):
    """Return (relation-or-None, counters); fixed dimension exactly three.

    coerce selects an executable exact ordered field. It does not expose
    symbolic coefficients to the algorithm. Ordinary float inputs are refused
    by the default Q2 coercion. All real operands are treated through field
    operations, comparisons and equality only.
    """
    if len(values) != 3 or not isinstance(bound, int) or bound < 1:
        raise ValueError('three exact values and a positive integer bound required')
    x = [coerce(v) for v in values]
    c = Counter()
    zero, one = coerce(0), coerce(1)

    def finish(answer, reason):
        if answer is not None:
            assert any(answer) and max(map(abs, answer)) <= 4*bound
            assert sum((v*k for v, k in zip(x, answer)), zero) == 0
        return answer, dict(bound=bound, accepted=answer is not None,
                             reason=reason, **c)

    for i, value in enumerate(x):
        if value == 0:
            return finish(tuple(int(i == j) for j in range(3)), 'zero_input')
    scale = max(-v if v < 0 else v for v in x)
    x = [v/scale for v in x]
    norm = _dot(x, x)
    projection = [[one*int(i == j)-x[i]*x[j]/norm for j in range(3)] for i in range(3)]
    rows = [r[:] for r in projection]
    a = [[int(i == j) for j in range(3)] for i in range(3)]
    inverse = [r[:] for r in a]
    cutoff_squared = one/(3*bound*bound)
    ell = bound.bit_length()
    round_cap = 16*(ell+1)
    coordinate_cap = 32*bound**4+2

    def norms():
        c['norm_evaluations'] += 3
        return [_dot(row, row) for row in rows]

    def track():
        c['max_integer_bits'] = max(c['max_integer_bits'],
                                    *(abs(v).bit_length() for row in a+inverse for v in row))
        if check_invariants:
            assert all(sum(a[i][k]*inverse[k][j] for k in range(3)) == int(i == j)
                       for i in range(3) for j in range(3))
            assert all(rows[i][j] == sum((a[i][k]*projection[k][j] for k in range(3)), zero)
                       for i in range(3) for j in range(3))
            assert all(v <= 1 for v in norms())

    def swap(i, j):
        rows[i], rows[j] = rows[j], rows[i]
        a[i], a[j] = a[j], a[i]
        for row in inverse:
            row[i], row[j] = row[j], row[i]
        c['integer_row_swaps'] += 1
        track()

    def subtract(i, j, q):
        if q == 0:
            return
        rows[i] = [v-q*u for v, u in zip(rows[i], rows[j])]
        a[i] = [v-q*u for v, u in zip(a[i], a[j])]
        for row in inverse:
            row[j] += q*row[i]
        c['integer_row_reductions'] += 1
        c['max_reduction_integer_bits'] = max(c['max_reduction_integer_bits'], abs(q).bit_length())
        # The intermediate first of two corner subtractions can have norm >1.
        c['max_integer_bits'] = max(c['max_integer_bits'],
                                    *(abs(v).bit_length() for row in a+inverse for v in row))

    def terminate_on_small(index):
        c['small_row_index'] = index
        others = [j for j in range(3) if j != index]
        transformed = [sum((x[k]*_integer_real(inverse[k][j], coerce, c)
                            for k in range(3)), zero) for j in others]
        if transformed[0] == transformed[1] == 0:
            assert _dot(rows[index], rows[index]) == 0
            first, second = ([inverse[k][j] for k in range(3)] for j in others)
            candidate = _integer_plane_reduce(first, second, c)
            reason = 'integer_kernel'
        else:
            pair = _pair(*transformed, 2*bound, c)
            if pair is None:
                return finish(None, 'small_row_excludes_bounded_pair')
            candidate = tuple(sum(inverse[k][j]*t for j, t in zip(others, pair)) for k in range(3))
            reason = 'bounded_pair'
        if max(map(abs, candidate)) > 4*bound:
            return finish(None, reason+'_too_long')
        return finish(candidate, reason)

    for outer in range(round_cap):
        lengths = norms()
        for i, length in enumerate(lengths):
            if length < cutoff_squared:
                return terminate_on_small(i)
        before = sum(lengths)
        # Sort three rows by squared norm; preserve the integer inverse.
        for i, j in ((0, 1), (1, 2), (0, 1)):
            if _dot(rows[j], rows[j]) < _dot(rows[i], rows[i]):
                swap(i, j)
        # Weak Gauss/LLL reduction of the two smaller rows. Every swap
        # decreases the first squared norm by a factor <3/4.
        for inner in range(round_cap):
            aa = _dot(rows[0], rows[0])
            ratio = _dot(rows[0], rows[1])/aa
            q = _floor_bounded(ratio+Fraction(1, 2), 2*bound+2, c)
            subtract(1, 0, q)
            lengths = norms()
            track()
            for i, length in enumerate(lengths):
                if length < cutoff_squared:
                    return terminate_on_small(i)
            if 4*lengths[1] < 3*lengths[0]:
                swap(0, 1)
                c['planar_gauss_swaps'] += 1
            else:
                break
        else:
            raise AssertionError('proved inner iteration cap exceeded')
        aa, bb = _dot(rows[0], rows[0]), _dot(rows[1], rows[1])
        cc = _dot(rows[0], rows[1])
        determinant = aa*bb-cc*cc
        assert determinant > 0
        s, t = _dot(rows[2], rows[0]), _dot(rows[2], rows[1])
        first = _floor_bounded((s*bb-t*cc)/determinant, coordinate_cap, c)
        second = _floor_bounded((t*aa-s*cc)/determinant, coordinate_cap, c)
        best = None
        for qi in (first, first+1):
            for qj in (second, second+1):
                candidate = [v-qi*u-qj*w for v, u, w in zip(rows[2], rows[0], rows[1])]
                length = _dot(candidate, candidate)
                if best is None or length < best[0]:
                    best = (length, qi, qj)
                c['corner_evaluations'] += 1
        subtract(2, 0, best[1])
        subtract(2, 1, best[2])
        after = sum(norms())
        assert 6*after <= 5*before
        c['contraction_rounds'] += 1
        track()
    raise AssertionError('proved outer iteration cap exceeded')


@total_ordering
@dataclass(frozen=True, eq=False)
class _Q23:
    """Verification field a+b*sqrt(3), a,b in Q(sqrt(2)); no floating point."""
    a: Q2 = Q2()
    b: Q2 = Q2()

    def __post_init__(self):
        object.__setattr__(self, 'a', Q2.coerce(self.a))
        object.__setattr__(self, 'b', Q2.coerce(self.b))

    @staticmethod
    def coerce(v):
        return v if isinstance(v, _Q23) else _Q23(Q2.coerce(v))

    def __add__(self, other):
        other = self.coerce(other)
        return _Q23(self.a+other.a, self.b+other.b)
    __radd__ = __add__

    def __neg__(self):
        return _Q23(-self.a, -self.b)

    def __sub__(self, other):
        return self+-self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other)+-self

    def __mul__(self, other):
        other = self.coerce(other)
        return _Q23(self.a*other.a+3*self.b*other.b, self.a*other.b+self.b*other.a)
    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        norm = other.a*other.a-3*other.b*other.b
        return self*_Q23(other.a/norm, -other.b/norm)

    def __eq__(self, other):
        other = self.coerce(other)
        return self.a == other.a and self.b == other.b

    def __lt__(self, other):
        d = self-other
        a, b = d.a, d.b
        if b == 0:
            return a < 0
        if a == 0:
            return b < 0
        if a > 0 and b > 0:
            return False
        if a < 0 and b < 0:
            return True
        return a*a < 3*b*b if a > 0 else a*a > 3*b*b


def verify():
    rng = random.Random(1821)
    rows = []
    for values, bound in [([1, 1, 1], 1), ([1, SQRT2, 1+SQRT2], 1),
                          ([1, Fraction(1, 10**100), Fraction(1, 10**100)], 1),
                          ([11, 27, 31], 20), ([1, 10**50, 10**100+1], 3)]:
        answer, counts = bounded_relation(values, bound, check_invariants=True)
        if values != [1, 10**50, 10**100+1]:
            assert answer is not None
        else:
            assert answer is None
        rows.append(counts)
    # A primitive relation in the forced plane can be too long even when
    # another relation exists between T and 4T; rejection is only complete at T.
    answer, counts = bounded_relation([-110, 66, -36], 2, check_invariants=True)
    assert answer is None and counts['reason'] == 'bounded_pair_too_long'
    assert not any(any(m) and sum(v*k for v, k in zip((-110, 66, -36), m)) == 0
                   for m in product(range(-2, 3), repeat=3))
    rows.append(counts)
    promised = 0
    for bound in (1, 2, 4, 8, 16, 32, 64):
        for _ in range(12):
            u = Q2(Fraction(rng.randrange(-9, 10), 7), Fraction(rng.randrange(1, 10), 11))
            v = Q2(Fraction(rng.randrange(1, 10), 13), Fraction(rng.randrange(-9, 10), 17))
            m = [rng.randrange(-bound, bound+1), rng.randrange(-bound, bound+1), rng.randrange(1, bound+1)]
            w = -(m[0]*u+m[1]*v)/m[2]
            answer, counts = bounded_relation([u, v, w], bound, check_invariants=True)
            assert answer is not None, (u, v, w, m, counts)
            rows.append(counts)
            promised += 1
    independent = 0
    sqrt3 = _Q23(0, 1)
    for bound in (1, 2, 4, 16, 64, 256):
        for values in ([1, SQRT2, sqrt3],
                       [1+sqrt3, sqrt3+SQRT2, 2+3*sqrt3],
                       [1, SQRT2, sqrt3/Fraction(10**50)+SQRT2+1]):
            answer, counts = bounded_relation(values, bound, coerce=_Q23.coerce, check_invariants=True)
            assert answer is None, (values, answer)
            rows.append(counts)
            independent += 1
    # Independent finite oracle: enumerate the coefficient cube and compare
    # the rational basis coefficients, without projection or Euclidean steps.
    exhaustive = relaxed = rejected = 0
    for bound in (1, 2, 3, 4):
        for _ in range(60):
            values = [Q2(rng.randrange(-8, 9), rng.randrange(-8, 9)) for _ in range(3)]
            exists = any(any(m) and sum(v.a*k for v, k in zip(values, m)) == 0
                         and sum(v.b*k for v, k in zip(values, m)) == 0
                         for m in product(range(-bound, bound+1), repeat=3))
            answer, counts = bounded_relation(values, bound, check_invariants=True)
            assert answer is not None or not exists
            if answer is not None:
                assert sum(v.a*k for v, k in zip(values, answer)) == 0
                assert sum(v.b*k for v, k in zip(values, answer)) == 0
                assert max(map(abs, answer)) <= 4*bound
                relaxed += int(not exists)
            else:
                rejected += 1
            exhaustive += 1
            rows.append(counts)
    rational_cubes = 0
    for bound in (1, 2, 3, 4):
        for _ in range(30):
            values = [rng.randrange(-25, 26) for _ in range(3)]
            exists = any(any(m) and sum(v*k for v, k in zip(values, m)) == 0
                         for m in product(range(-bound, bound+1), repeat=3))
            answer, counts = bounded_relation(values, bound, check_invariants=True)
            assert answer is not None or not exists
            if answer is not None:
                assert sum(v*k for v, k in zip(values, answer)) == 0
            rows.append(counts)
            rational_cubes += 1
    invalid = 0
    for values, bound in (([], 1), ([1, 2], 1), ([1, 2, 3], 0),
                          ([1, 2, 3], Fraction(3, 2)), ([1.0, 2, 3], 1)):
        try:
            bounded_relation(values, bound)
        except (TypeError, ValueError):
            invalid += 1
        else:
            raise AssertionError('invalid input accepted')
    # Check the test field's comparator by independent rational enclosures
    # of sqrt(2), sqrt(3), sqrt(6). Integer isqrt is verification-only.
    field_checks = 0
    for _ in range(160):
        value = _Q23(Q2(Fraction(rng.randrange(-20, 21), 11), rng.randrange(-10, 11)),
                      Q2(rng.randrange(-10, 11), Fraction(rng.randrange(-20, 21), 13)))
        coefficients = (value.a.b, value.b.a, value.b.b)
        bits = 8
        while True:
            scale = 1 << bits
            lo = hi = value.a.a
            for radicand, coefficient in zip((2, 3, 6), coefficients):
                root = isqrt(radicand*scale*scale)
                left, right = Fraction(root, scale), Fraction(root+1, scale)
                if coefficient < 0:
                    left, right = right, left
                lo += coefficient*left
                hi += coefficient*right
            if lo > 0 or hi < 0:
                assert (value > 0)-(value < 0) == (1 if lo > 0 else -1)
                break
            if value == 0:
                assert value.a.a == 0 and not any(coefficients)
                break
            bits *= 2
        field_checks += 1
    return dict(promised_relation_cases=promised, independent_triples_rejected=independent,
                exhaustive_cube_checks=exhaustive, relaxed_acceptances=relaxed,
                random_rejections=rejected, independent_test_field_comparisons=field_checks,
                rational_cube_checks=rational_cubes, invalid_inputs_rejected=invalid,
                terminal_reasons=dict(sorted(Counter(r['reason'] for r in rows).items())),
                explicit_cases=6, max_contraction_rounds=max(r.get('contraction_rounds', 0) for r in rows),
                max_integer_bits=max(r.get('max_integer_bits', 0) for r in rows),
                algorithm_uses_square_roots=False, arbitrary_real_floor_used=False,
                integer_bit_costs_unit=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.parse_args()
    print(json.dumps(dict(verification=verify()), indent=2))
