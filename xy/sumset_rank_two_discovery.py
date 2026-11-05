"""Joint recovery of bounded rank-two coordinates, with no supplied order/scale.

discover() uses the proved projected-planar bounded relation routine. The
reduction makes at most n triple queries and O_p(n log^2(n+1)) other work.
The conservative oracle bound is polynomial in log T, including integer bit
costs. run() therefore sorts the promised class in O_p(n^2), including all
discovery, and falls back to comparison sorting on rejection. Coordinates
may be relaxed beyond the original bound; exact data and fixed p are required.

discover_with_oracle remains an explicit callback interface for testing the
reduction independently. Test-only symbolic/enumerating oracles do not
establish the production complexity bound. See notes/sumset-lattice-drift.md.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import permutations
import json
from math import gcd, lcm
import random

from .sumset_lattice import _quotient
from .bounded_relations import bounded_relation
from .sumset_quadratic_axis import Q2, SQRT2, _interval_sign
from .sumset_rank_two import run as rank_two_sort
from .sumset_runs import _sort


def discover_lattice(y, span_cap, c):
    """Complete unknown-step lattice detector for integer span <=span_cap."""
    origin, high = min(y), max(y)
    height = high-origin
    if height == 0:
        return origin, Q2(1), [0]*len(y)
    cutoff, unit = height/span_cap, height
    for value in y:
        a, b = unit, value-origin
        if a < b:
            a, b = b, a
        while b != 0:
            c['lattice_cutoff_checks'] += 1
            if b < cutoff:
                return None
            quotient = _quotient(a, b, span_cap+1, c, 'lattice_euclid')
            a, b = b, a-quotient*b
            c['lattice_divisions'] += 1
        unit = a
    coordinates = []
    for value in y:
        coordinate = _quotient(value-origin, unit, span_cap+1, c, 'lattice_lift')
        assert coordinate*unit == value-origin
        coordinates.append(coordinate)
    return origin, unit, coordinates


def _normalise(shift, g, h, a, b):
    """Positive largest generator, nonnegative integer coordinates."""
    if g < 0:
        g, a = -g, [-v for v in a]
    if h < 0:
        h, b = -h, [-v for v in b]
    if g < h:
        g, h, a, b = h, g, b, a
    if g == 0:
        g = Q2(1)
    amin, bmin = min(a), min(b)
    shift += g*amin+h*bmin
    return dict(shift=shift, scale=g, alpha=h/g,
                a=[v-amin for v in a], b=[v-bmin for v in b])


def discover_with_oracle(y, relation, max_power=2):
    """Bounded rank-two recovery, conditional on the documented oracle.

    Promise: y_i=t+g*A_i+h*B_i, integer A_i,B_i in [0,n**p]. Nothing
    except p and the values is supplied. All accepted identities are checked.
    None from the detector is conclusive only if the oracle contract holds.
    """
    if not y or not isinstance(max_power, int) or max_power < 1:
        raise ValueError('nonempty input and a positive fixed exponent required')
    y = [Q2.coerce(v) for v in y]
    n, c = len(y), Counter()
    bound = n**max_power
    threshold, rank_one_cap = 2*bound**2, 48*bound**4

    def finish(certificate, reason):
        if certificate is not None:
            largest = max(certificate['a']+certificate['b'])
            power = 1
            while n > 1 and n**power < largest:
                power += 1
            certificate['coordinate_power'] = power
            for i, value in enumerate(y):
                assert value == certificate['shift']+certificate['scale']*(
                    certificate['a'][i]+certificate['alpha']*certificate['b'][i])
                c['certificate_checks'] += 1
        return certificate, dict(n=n, bound=bound, relation_threshold=threshold,
                                  rank_one_cap=rank_one_cap, accepted=certificate is not None,
                                  reason=reason, oracle_cost_included=False, **c)

    lattice = discover_lattice(y, rank_one_cap, c)
    if lattice is not None:
        shift, g, a = lattice
        return finish(_normalise(shift, g, Q2(), a, [0]*n), 'rank_one')

    def query(values):
        c['relation_calls'] += 1
        answer = relation(tuple(values), threshold)
        if answer is None:
            return None
        if (len(answer) != len(values) or
                any(not isinstance(v, int) for v in answer) or
                not any(answer) or max(map(abs, answer)) > 4*threshold or
                sum((v*k for v, k in zip(values, answer)), Q2()) != 0):
            raise ValueError('relation oracle returned an invalid certificate')
        c['relation_certificate_checks'] += 1
        return tuple(answer)

    offsets = [v-y[0] for v in y]
    u = next(v for v in offsets if v != 0)
    v = None
    for candidate in offsets:
        if candidate == 0:
            continue
        # A relation of pair norm <=T puts {0,u,candidate} on an integer
        # lattice of span <=2T. Acceptance certifies a pair relation of norm
        # <=2T; rejection certifies absence at T. No pair oracle is needed.
        c['pair_tests'] += 1
        if discover_lattice([Q2(), u, candidate], 2*threshold, c) is None:
            v = candidate
            break
    if v is None:
        return finish(None, 'no_independent_anchor_after_rank_one_rejection')
    rationals, denominator = [], 1
    for w in offsets:
        answer = query([u, v, w])
        if answer is None or answer[2] == 0:
            return finish(None, 'missing_usable_triple_relation')
        aa, bb = Fraction(-answer[0], answer[2]), Fraction(-answer[1], answer[2])
        denominator = lcm(denominator, aa.denominator, bb.denominator)
        c['denominator_updates'] += 1
        if denominator > threshold:
            return finish(None, 'common_denominator_exceeds_bound')
        rationals.append((aa, bb))
    a = [aa.numerator*(denominator//aa.denominator) for aa, _ in rationals]
    b = [bb.numerator*(denominator//bb.denominator) for _, bb in rationals]
    if max(map(abs, a+b)) > threshold:
        return finish(None, 'integer_coordinates_exceed_bound')
    c['common_denominator'] = denominator
    certificate = _normalise(y[0], u/denominator, v/denominator, a, b)
    return finish(certificate, 'rank_two_with_oracle')


def run_with_oracle(x, y, relation, max_power=2):
    """Accepted-path sorting; returns None on rejection, with no fallback."""
    if not x or len(x) != len(y):
        raise ValueError('equal nonempty axes required')
    certificate, counts = discover_with_oracle(y, relation, max_power)
    if certificate is None:
        return None, counts
    scale, shift = certificate['scale'], certificate['shift']
    result, work = rank_two_sort([Q2.coerce(v)/scale for v in x],
                                 certificate['a'], certificate['b'],
                                 certificate['alpha'], certificate['coordinate_power'])
    counts['sort'] = work
    return [(value*scale+shift, i, j) for value, i, j in result], counts


def discover(y, max_power=2):
    """Actual same-model detector; no caller-supplied relation oracle."""
    work = Counter()

    def relation(values, bound):
        answer, counts = bounded_relation(values, bound)
        work['calls'] += 1
        work['outcome_'+counts['reason']] += 1
        for key, value in counts.items():
            if isinstance(value, int) and not isinstance(value, bool) and key != 'bound':
                if key.startswith('max_'):
                    work[key] = max(work[key], value)
                else:
                    work[key] += value
        return answer

    certificate, counts = discover_with_oracle(y, relation, max_power)
    counts['oracle_cost_included'] = True
    counts['oracle_supplied'] = False
    counts['relation_method'] = 'projected_planar_reduction'
    counts['relation_work'] = dict(work)
    return certificate, counts


def run(x, y, max_power=2):
    """Full sorting; quadratic guarantee on the promised rank-two class."""
    if not x or len(x) != len(y):
        raise ValueError('equal nonempty axes required')
    x, y = [Q2.coerce(v) for v in x], [Q2.coerce(v) for v in y]
    certificate, counts = discover(y, max_power)
    if certificate is None:
        c = Counter()
        sx, sy = _sort(x, c, 'axis'), _sort(y, c, 'axis')
        values = [(xx+yy, i, j) for i, xx in enumerate(sx) for j, yy in enumerate(sy)]
        result = _sort(values, c, 'fallback')
        counts['fallback_work'] = dict(c)
        counts['fallback_used'] = True
        return result, counts
    scale, shift = certificate['scale'], certificate['shift']
    result, work = rank_two_sort([v/scale for v in x], certificate['a'], certificate['b'],
                                 certificate['alpha'], certificate['coordinate_power'])
    counts['sort'] = work
    counts['fallback_used'] = False
    return [(value*scale+shift, i, j) for value, i, j in result], counts


def _primitive(values):
    multiple = lcm(*(v.denominator for v in values))
    integers = [int(v*multiple) for v in values]
    common = gcd(*integers)
    return tuple(v//common for v in integers) if common else None


def _extended_gcd(a, b):
    old_r, r, old_s, s, old_t, t = a, b, 1, 0, 0, 1
    while r:
        q = old_r//r
        old_r, r, old_s, s, old_t, t = r, old_r-q*r, s, old_s-q*s, t, old_t-q*t
    return old_r, old_s, old_t


def _test_oracle(values, bound):
    """Verification ONLY: inspect symbolic coefficients; enumerate if rank 1.

    Complete for the test field, but neither representation inspection nor
    the enumeration cost is part of the arbitrary-real discovery theorem.
    """
    values = [Q2.coerce(v) for v in values]
    for i, value in enumerate(values):
        if value == 0:
            return tuple(int(j == i) for j in range(len(values)))
    aa, bb = [v.a for v in values], [v.b for v in values]
    if len(values) == 2:
        if aa[0]*bb[1] != aa[1]*bb[0]:
            return None
        row = aa if any(aa) else bb
        result = _primitive([row[1], -row[0]])
        return result if max(map(abs, result)) <= 4*bound else None
    cross = [aa[1]*bb[2]-aa[2]*bb[1], aa[2]*bb[0]-aa[0]*bb[2],
             aa[0]*bb[1]-aa[1]*bb[0]]
    if any(cross):
        result = _primitive(cross)
        return result if max(map(abs, result)) <= 4*bound else None
    row = aa if any(aa) else bb
    multiple = lcm(*(v.denominator for v in row))
    a, b, cc = [int(v*multiple) for v in row]
    common, s, t = _extended_gcd(abs(a), abs(b))
    s, t = s*(1 if a > 0 else -1), t*(1 if b > 0 else -1)
    da, db = b//common, -a//common
    # Enumerate the third coefficient; solve the other two by one interval
    # of integer shifts. This deliberately has polynomial-in-bound cost.
    for third in range(-bound, bound+1):
        target = -cc*third
        if target % common:
            continue
        base_a, base_b = s*(target//common), t*(target//common)
        low, high = None, None
        feasible = True
        for origin, step in ((base_a, da), (base_b, db)):
            if step == 0:
                if abs(origin) > bound:
                    feasible = False
                    break
                continue
            lower, upper = Fraction(-bound-origin, step), Fraction(bound-origin, step)
            if lower > upper:
                lower, upper = upper, lower
            li = -((-lower.numerator)//lower.denominator)
            ui = upper.numerator//upper.denominator
            low = li if low is None else max(low, li)
            high = ui if high is None else min(high, ui)
        if feasible and low <= high:
            k = low
            result = (base_a+k*da, base_b+k*db, third)
            if any(result):
                return result
            if low < high:
                return (base_a+(k+1)*da, base_b+(k+1)*db, third)
    return None


def verify():
    rng = random.Random(1820)
    full = production_full = rank_one = rank_two = rational_degenerate = 0
    cases = []
    for n in range(2, 13):
        for _ in range(4):
            a, b = ([rng.randrange(n+1) for _ in range(n)] for _ in range(2))
            for g, h in ((Q2(3), SQRT2), (-SQRT2/10**40, Q2(Fraction(1, 10**40)))):
                cases.append((n, a, b, g, h))
    # Rational generators with arbitrarily fine common lattice: the small
    # lattice detector must reject, while rank-two recovery must still work.
    for denominator in (10**30+1, 10**80+7):
        cases.append((5, [0, 1, 0, 3, 2], [0, 0, 1, 2, 4], Q2(1), Q2(Fraction(1, denominator))))
    # Duplicate points, collinear coordinates, constant data and small-ratio
    # rational degeneracy all belong on the rank-one path.
    cases += [(5, [0, 1, 2, 3, 4], [0, 1, 2, 3, 4], SQRT2, Q2(2)),
              (5, [3]*5, [2]*5, SQRT2, Q2(2)),
              (5, [0, 1, 0, 3, 2], [0, 0, 1, 2, 4], Q2(3), Q2(Fraction(2, 7)))]
    for n, a, b, g, h in cases:
        y = [Q2(10**60)+g*aa+h*bb for aa, bb in zip(a, b)]
        rng.shuffle(y)
        x = [Q2(Fraction(rng.randrange(-20, 21), 13), i%3) for i in range(n)]
        result, c = run_with_oracle(x, y, _test_oracle, 1)
        assert result is not None, (n, a, b, g, h, c)
        expected = sorted((xx+yy, i, j) for i, xx in enumerate(sorted(x))
                          for j, yy in enumerate(sorted(y)))
        assert result == expected
        actual, actual_counts = run(x, y, 1)
        assert actual == expected and not actual_counts['fallback_used']
        assert actual_counts['relation_work'].get('calls', 0) <= n
        production_full += 1
        for left, right in zip(result, result[1:]):
            sign = _interval_sign(right[0]-left[0])
            assert sign > 0 or sign == 0 and left[1:] < right[1:]
        assert c.get('relation_calls', 0) <= n
        if c['reason'] == 'rank_one':
            rank_one += 1
        else:
            rank_two += 1
            rational_degenerate += int(g.b == h.b == 0)
        full += 1
    # Checking an alleged oracle answer is compulsory even though oracle
    # completeness/complexity cannot be checked from an individual answer.
    invalid = 0
    for bad in (lambda v, t: (0,)*len(v), lambda v, t: (4*t+1,)+(0,)*(len(v)-1),
                lambda v, t: (1,)*len(v)):
        try:
            discover_with_oracle([0, 1, SQRT2], bad, 1)
        except ValueError:
            invalid += 1
        else:
            raise AssertionError('invalid oracle answer accepted')
    assert rational_degenerate == 2
    # Anchors (2,0),(0,3) have determinant 6; separate coordinate
    # denominators 2 and 3 must combine to 6, not a growing product.
    certificate, denominator_check = discover_with_oracle(
        [0, 2, 3*SQRT2, 1+SQRT2], _test_oracle, 1)
    assert certificate is not None and denominator_check['common_denominator'] == 6
    # Nonprimitive relations and every ordering of the same input must work.
    permutation_checks = 0
    for y in permutations([Q2(), Q2(2), 3*SQRT2, 1+SQRT2]):
        def doubled(values, bound):
            answer = _test_oracle(values, bound)
            return None if answer is None else tuple(2*v for v in answer)
        certificate, counts = discover_with_oracle(y, doubled, 1)
        assert certificate is not None
        permutation_checks += 1
    fallback_checks = 0
    for y in ([0, 1, SQRT2, SQRT2/10**70+Fraction(1, 10**90)],
              [0, 1, SQRT2, 10**80*SQRT2+Fraction(1, 10**60)]):
        x = [0, Fraction(1, 3), 10**40, -SQRT2]
        result, counts = run(x, y, 1)
        expected = sorted((Q2.coerce(xx)+Q2.coerce(yy), i, j)
                          for i, xx in enumerate(sorted(x)) for j, yy in enumerate(sorted(y)))
        assert result == expected and counts['fallback_used']
        fallback_checks += 1
    single, counts = run([SQRT2], [Fraction(-5, 7)], 1)
    assert single == [(SQRT2-Fraction(5, 7), 0, 0)] and not counts['fallback_used']
    return dict(full_sorts_with_test_only_oracle=full, full_sorts_with_production_relations=production_full,
                rank_one_cases=rank_one,
                rank_two_cases=rank_two, fine_rational_lattice_rank_two_cases=rational_degenerate,
                invalid_oracle_answers_rejected=invalid,
                all_orderings_with_nonprimitive_relations=permutation_checks,
                common_denominator_check=denominator_check['common_denominator'],
                arbitrary_input_fallback_checks=fallback_checks,
                singleton_check=True,
                oracle_implementation_meets_target=True,
                unconditional_joint_discovery_proved=True,
                unrestricted_quadratic_sorting_proved=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.parse_args()
    print(json.dumps(dict(verification=verify()), indent=2))
