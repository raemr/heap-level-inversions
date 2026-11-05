"""Find a bounded lattice-with-drift certificate from the values of Y.

For fixed p, discovery costs O_p(n log(n+1)) in the exact real RAM.
It succeeds whenever the GIVEN ORDER admits Y_j=t+d*(A_j+alpha*j),
d>0, integer 0<=A_j<=n^p and alpha in [0,2], although none of these
parameters is supplied. Accepted certificates may use the larger coordinate
bound n^p+2(n-1), at most n^(p+2). This is a bounded-relaxation detector,
not an exact membership decision at the original bound and not a search
over arbitrary permutations. Every accepted certificate is checked exactly.

Second differences remove t and alpha. A truncated Euclidean algorithm
finds their common unit or rejects when a nonzero remainder is too small
for the promised coordinate bound. Rejection terminates on arbitrary real
inputs, including incommensurable second differences. The classical Euclidean
method is not claimed as new; the proof and scope are in
notes/sumset-lattice-drift.md. Executable arithmetic uses Q(sqrt(2)).

The run() wrapper sorts accepted cases in O_p(n^2), including discovery.
Rejected cases use charged comparison mergesort in O(n^2 log(n+1)).
Run from the root: python3 -m xy.sumset_drift_discovery --verify
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
import random

from .sumset_lattice import _quotient
from .sumset_quadratic_axis import Q2, SQRT2, _interval_sign, run as certified_sort
from .sumset_runs import _sort


def discover(y, max_power=2):
    """Return (certificate, counters), or (None, counters) on rejection.

    A certificate contains exact shift, positive scale, alpha in [0,1),
    and nonnegative integer coordinates in the original sequence order.
    Neither sorting Y nor interpreting its symbolic coefficients is used.
    """
    if not y:
        raise ValueError('nonempty Y required')
    if not isinstance(max_power, int) or max_power < 1:
        raise ValueError('max_power must be a fixed positive integer')
    y = [Q2.coerce(v) for v in y]
    n, c = len(y), Counter()
    bound, span_cap = n**max_power, n**max_power+2*(n-1)
    curvatures, height = [], Q2()
    for j in range(n-2):
        value = y[j+2]-2*y[j+1]+y[j]
        magnitude = -value if value < 0 else value
        curvatures.append(value)
        c['second_difference_evaluations'] += 1
        c['height_comparisons'] += 1
        if magnitude > height:
            height = magnitude

    def finish(certificate, reason=None):
        # Across pairs, decreases in the current common unit telescope.
        assert c['euclid_divisions'] <= 2*max(0, n-2)+2*(2*bound).bit_length()+4
        if certificate is not None:
            assert certificate['scale'] > 0 and 0 <= certificate['alpha'] < 1
            assert all(isinstance(v, int) and 0 <= v <= span_cap
                       for v in certificate['coordinates'])
            for j, value in enumerate(y):
                c['certificate_checks'] += 1
                assert value == certificate['shift']+certificate['scale']*(
                    certificate['coordinates'][j]+certificate['alpha']*j)
        return certificate, dict(accepted=certificate is not None, reason=reason,
                                 n=n, input_power=max_power, input_coordinate_bound=bound,
                                 output_coordinate_cap=span_cap, **c)

    if height == 0:
        step = y[1]-y[0] if n>1 else Q2()
        if step == 0:
            shift, scale, coordinates = y[0], Q2(1), [0]*n
        elif step > 0:
            shift, scale, coordinates = y[0], step, list(range(n))
        else:
            shift, scale, coordinates = y[-1], -step, list(range(n-1, -1, -1))
        c['affine_cases'] += 1
        return finish(dict(shift=shift, scale=scale, alpha=Q2(), coordinates=coordinates,
                           certificate_power=max_power+2))

    limit, unit = 2*bound, height
    cutoff = height/limit
    pair_cap = 2*limit.bit_length()+4
    for value in curvatures:
        magnitude = -value if value < 0 else value
        left, right = (unit, magnitude) if unit >= magnitude else (magnitude, unit)
        steps = 0
        while right != 0:
            c['cutoff_comparisons'] += 1
            if right < cutoff:
                return finish(None, 'nonzero Euclidean remainder below the admissible unit')
            quotient = _quotient(left, right, limit+1, c, 'euclid_quotient')
            remainder = left-quotient*right
            c['euclid_divisions'] += 1
            assert 0 <= remainder < right
            left, right = right, remainder
            steps += 1
            assert steps <= pair_cap
        c['max_pair_steps'] = max(c['max_pair_steps'], steps)
        unit = left

    integers = []
    for value in curvatures:
        negative = value < 0
        magnitude = -value if negative else value
        coefficient = _quotient(magnitude, unit, limit+1, c, 'curvature_quotient')
        c['curvature_integer_checks'] += 1
        assert coefficient*unit == magnitude
        integers.append(-coefficient if negative else coefficient)
    beta = (y[1]-y[0])/unit
    c['slope_bound_comparisons'] += 2
    slope_cap = bound+2
    if beta < -slope_cap or beta > slope_cap:
        return finish(None, 'slope relative to recovered unit exceeds the promise bound')
    floor_beta = _quotient(beta+slope_cap, 1, 2*slope_cap+1, c, 'slope_quotient')-slope_cap
    alpha = beta-floor_beta
    integers_twice_integrated = [0, 0]
    for coefficient in integers:
        integers_twice_integrated.append(coefficient+2*integers_twice_integrated[-1]
                                         -integers_twice_integrated[-2])
        c['integer_recurrence_steps'] += 1
    raw = [value+floor_beta*j for j, value in enumerate(integers_twice_integrated)]
    low, high = min(raw), max(raw)
    c['coordinate_scan_entries'] += n
    if high-low > span_cap:
        return finish(None, 'recovered coordinate span exceeds the relaxed certificate cap')
    coordinates = [value-low for value in raw]
    return finish(dict(shift=y[0]+unit*low, scale=unit, alpha=alpha,
                       coordinates=coordinates, certificate_power=max_power+2))


def run(x, y, max_power=2):
    """Always return an exact sorted Cartesian product; expose the chosen path."""
    if not x or len(x) != len(y):
        raise ValueError('equal nonempty axes required')
    x, y = [Q2.coerce(v) for v in x], [Q2.coerce(v) for v in y]
    certificate, discovery = discover(y, max_power)
    n = len(x)
    if certificate is not None:
        scale, shift = certificate['scale'], certificate['shift']
        answer, sorting = certified_sort([v/scale for v in x], certificate['coordinates'],
                                         certificate['alpha'], certificate['certificate_power'])
        answer = [(scale*value+shift, i, j) for value, i, j in answer]
        return answer, dict(path='discovered_drift', discovery=discovery, sorting=sorting,
                            normalization_divisions=n, output_rescalings=n*n)
    c = Counter()
    x, y = _sort(x, c, 'axis'), _sort(y, c, 'axis')
    answer = _sort([(a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y)],
                   c, 'fallback')
    c['sum_evaluations'] += n*n
    c['output_writes'] += n*n
    return answer, dict(path='comparison_fallback', discovery=discovery, sorting=dict(c))


def _check_certificate(y, certificate):
    """Replay a certificate by forward reconstruction, independent of Euclid."""
    assert _interval_sign(certificate['scale']) > 0
    assert _interval_sign(certificate['alpha']) >= 0
    assert _interval_sign(1-certificate['alpha']) > 0
    for j, a in enumerate(certificate['coordinates']):
        assert isinstance(a, int) and a >= 0
        value = certificate['shift']+certificate['scale']*(a+certificate['alpha']*j)
        assert value == Q2.coerce(y[j])


def _check_sort(x, y, p=2):
    answer, counts = run(x, y, p)
    sx, sy = sorted(Q2.coerce(v) for v in x), sorted(Q2.coerce(v) for v in y)
    assert answer == sorted((a+b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy))
    for left, right in zip(answer, answer[1:]):
        sign = _interval_sign(right[0]-left[0])
        assert sign > 0 or sign == 0 and left[1:] < right[1:]
    return counts


def _brute_member(y, bound):
    """Finite original-promise oracle, with no Euclidean algorithm.

    Enumerate all A, obtain d from one nonzero second difference, then solve
    for alpha and translation. Used only on tiny instances. This tests the
    one-way completeness promise, not equivalence with relaxed acceptance.
    """
    y = [Q2.coerce(v) for v in y]
    second = [y[j+2]-2*y[j+1]+y[j] for j in range(len(y)-2)]
    if all(value == 0 for value in second):
        return True
    pivot = next(j for j, value in enumerate(second) if value != 0)
    for a in product(range(bound+1), repeat=len(y)):
        divisor = a[pivot+2]-2*a[pivot+1]+a[pivot]
        if not divisor:
            continue
        scale = second[pivot]/divisor
        if scale <= 0:
            continue
        alpha = (y[1]-y[0])/scale-(a[1]-a[0])
        if not 0 <= alpha <= 2:
            continue
        origin = y[0]-scale*a[0]
        if all(value == origin+scale*(a[j]+alpha*j) for j, value in enumerate(y)):
            return True
    return False


def verify():
    promised = full = independent = rejected = 0
    for n in range(1, 6):
        for coordinates in product((0, 1, n), repeat=n):
            # Vary parameters without assuming symbolic access inside discovery.
            for alpha, scale in ((Q2(), Q2(Fraction(1, 7))),
                                 (SQRT2, Q2(3, 1)), (Q2(2), Q2(Fraction(1, 10**40)))):
                y = [Q2(10**60, Fraction(-3, 5))+scale*(a+alpha*j)
                     for j, a in enumerate(coordinates)]
                certificate, counts = discover(y, 1)
                assert certificate is not None
                _check_certificate(y, certificate)
                assert max(certificate['coordinates']) <= n+2*(n-1)
                assert counts.get('euclid_divisions', 0) <= max(0, n-2)*(2*(2*n).bit_length()+4)
                promised += 1
    rng = random.Random(1817)
    for n in range(2, 25):
        for alpha in (0, Fraction(1, 3), SQRT2, 2):
            p = 1+n%3
            coordinates = [rng.randrange(n**p+1) for _ in range(n)]
            scale = Q2(Fraction(1, 10**30), Fraction(1, 10**31)) if n%2 else Q2(10**30, 1)
            shift = Q2(-10**80, Fraction(1, 17))
            y = [shift+scale*(a+alpha*j) for j, a in enumerate(coordinates)]
            x = [Q2(Fraction(rng.randrange(-n*n, n*n), 7), i%3) for i in range(n)]
            counts = _check_sort(x, y, p)
            assert counts['path'] == 'discovered_drift'
            full += 1
    # Irrational ratios and a tiny rational remainder both trigger the cutoff.
    # The second example has curvatures 1 and 1+10^-100: finite Euclid alone
    # is insufficient to guarantee the promised complexity or coordinate bound.
    for y in ([0, 1, SQRT2, 4], [0, 0, 1, 3+Fraction(1, 10**100)]):
        certificate, counts = discover(y, 1)
        assert certificate is None
        assert counts['reason'].startswith('nonzero Euclidean')
        assert _check_sort([0, 1, 1, 3], y, 1)['path'] == 'comparison_fallback'
        rejected += 1; full += 1
    for _ in range(28):
        y = [Q2(rng.randrange(5), rng.randrange(4)) for _ in range(4)]
        belongs = _brute_member(y, 4)
        certificate, _ = discover(y, 1)
        if belongs:
            assert certificate is not None
        if certificate is not None:
            _check_certificate(y, certificate)
        else:
            assert not belongs
        _check_sort([0, Fraction(1, 3), SQRT2, -7], y, 1)
        full += 1; independent += 1
    # Acceptance really is relaxed: this axis has no bound-4 representation.
    # Its curvatures -4,5 force d=1/k; the endpoint drop then requires
    # A_0-A_3=6*k+3*alpha >= 6, contradicting the bound 4.
    y = [6, 5, 0, 0]
    certificate, _ = discover(y, 1)
    assert certificate is not None and not _brute_member(y, 4)
    _check_certificate(y, certificate)
    assert max(certificate['coordinates']) > 4
    _check_sort([0, 1, SQRT2, 3], y, 1)
    full += 1
    independent += 1
    invalid = 0
    for args in (([],), ([0.0, 1],), ([0, 1], 0)):
        try:
            discover(*args)
        except (ValueError, TypeError):
            invalid += 1
        else:
            raise AssertionError('invalid discovery input accepted')
    return dict(promised_discovery_checks=promised, exact_full_sort_checks=full,
                brute_promise_oracle_checks=independent,
                cutoff_rejections=rejected, invalid_inputs_rejected=invalid)


def experiment():
    rng, rows = random.Random(1818), []
    for n in (16, 32, 64, 128):
        x = [Fraction(rng.randrange(-n*n, n*n), 11) for _ in range(n)]
        axes = {
            'shifted_scaled_quadratic': [Q2(10**40, -1)+Q2(2, 1)*(j*j+SQRT2*j) for j in range(n)],
            'nonmonotone_hidden_offsets': [Q2(-17, 1)+Q2(Fraction(1, 7), 1)*(
                rng.randrange(n*n+1)+SQRT2*j) for j in range(n)],
            'incommensurable_axis': [Q2(j*j, j*j*j) for j in range(n)],
        }
        for name, y in axes.items():
            counts = _check_sort(x, y)
            rows.append(dict(n=n, family=name, path=counts['path'], discovery=counts['discovery'],
                             output_entries=n*n,
                             sorting_key_decisions=counts['sorting'].get('total_value_comparisons',
                                 counts['sorting'].get('fallback_comparisons', 0)),
                             radix_scatter_writes=counts['sorting'].get('radix_scatter_writes', 0)))
    return dict(seed=1818, timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run exact verification (also the default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
