"""Discover lattice-with-drift structure from unordered Y, with scale supplied.

For fixed p>=1 and positive supplied d, a promised representation is
Y[pi(j)]=tau+d*(A[j]+alpha*j), integer 0<=A[j]<=n**p, 0<=alpha<=2.
Discovery takes O_p(n^2) time, O(n) space, including all bounded quotients.
It returns a checked certificate with alpha in [0,1), integer coordinates
of span <= n**p+3*(n-1), or rejects. Every promised instance is accepted;
acceptance has the stated relaxed span, not exact membership at n**p.

Residues modulo d must form a finite rotation orbit with multiplicities.
Anchor differences give <=n candidate rotations. A sorted linear merge
constructs each successor graph; a multiplicity-defect filter followed by
an actual traversal prevents false acceptance of disconnected cycles.
No real hashing, arbitrary real floor, or symbolic coefficient inspection
is used. Exact executable arithmetic is Q(sqrt(2)); bit costs are separate.
Proof and scope: notes/sumset-lattice-drift.md, Section 7.
Run: python3 -m xy.sumset_unordered_drift --verify
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
import json
import random

from .sumset_lattice import _quotient
from .sumset_quadratic_axis import Q2, SQRT2, _interval_sign, run as certified_sort
from .sumset_runs import _sort


def _try_rotation(residues, groups, step, c):
    """Try one step on sorted distinct residues with lists of occurrence IDs.

Return a permutation of all occurrences, or None. The translation merge
and defect scan cost O(q); a traversal costs at most O(n). The graph is
not presumed connected just because its multiplicity defect is <=1.
"""
    q = len(residues)
    counts = [len(group) for group in groups]
    n = sum(counts)
    shifted, split = [], q
    for k, value in enumerate(residues):
        moved = value+step
        c['rotation_wrap_checks'] += 1
        if moved >= 1:
            moved -= 1
            if split == q:
                split = k
        shifted.append((moved, k))
    shifted = shifted[split:]+shifted[:split]
    successor, incoming = [None]*q, [0]*q
    a = b = 0
    while a < q and b < q:
        moved, source = shifted[a]
        c['rotation_merge_decisions'] += 1
        if moved == residues[b]:
            successor[source] = b
            incoming[b] = counts[source]
            a += 1; b += 1
        elif moved < residues[b]:
            a += 1
        else:
            b += 1
    positive, start = 0, 0
    for k in range(q):
        c['defect_scan_entries'] += 1
        excess = counts[k]-incoming[k]
        if excess > 0:
            positive += excess
            start = k
    if positive > 1:
        c['defect_rejections'] += 1
        return None
    # Zero defect means a union of weighted cycles; choose an arbitrary one.
    # A true single orbit uses all entries; disconnected cycles fail below.
    used, order, node = [0]*q, [], start
    for _ in range(n):
        c['orbit_visit_attempts'] += 1
        if node is None or used[node] == counts[node]:
            c['traversal_rejections'] += 1
            return None
        order.append(groups[node][used[node]])
        used[node] += 1
        node = successor[node]
    assert used == counts
    return order


def discover(y, scale, max_power=2):
    """Find any checked certificate; the input order is irrelevant to acceptance."""
    if not y or not isinstance(max_power, int) or max_power < 1:
        raise ValueError('nonempty Y and fixed positive integer max_power required')
    y, scale = [Q2.coerce(v) for v in y], Q2.coerce(scale)
    if scale <= 0:
        raise ValueError('positive supplied scale required')
    n, c = len(y), Counter()
    bound, span_limit = n**max_power, n**max_power+2*(n-1)
    coordinate_cap = bound+3*(n-1)
    low, high = min(y), max(y)
    c['input_extreme_entries'] += 2*n

    def finish(certificate, reason=None):
        assert c['candidate_rotations'] <= n
        assert c['rotation_merge_decisions'] <= 2*n*n
        assert c['orbit_visit_attempts'] <= n*n
        return certificate, dict(accepted=certificate is not None, reason=reason,
            n=n, input_power=max_power, input_coordinate_bound=bound,
            output_coordinate_cap=coordinate_cap, **c)

    if high-low > scale*span_limit:
        return finish(None, 'axis span exceeds the promise bound at the supplied scale')
    integer_parts, residue_pairs = [], []
    for i, value in enumerate(y):
        normalized = (value-low)/scale
        c['normalization_divisions'] += 1
        integer = _quotient(normalized, 1, span_limit+1, c, 'input_quotient')
        residue = normalized-integer
        assert 0 <= residue < 1
        integer_parts.append(integer)
        residue_pairs.append((residue, i))
    residue_pairs = _sort(residue_pairs, c, 'residue_order')
    residues, groups = [], []
    residue_by_input = [None]*n
    for residue, i in residue_pairs:
        residue_by_input[i] = residue
        c['residue_group_checks'] += 1
        if not residues or residue != residues[-1]:
            residues.append(residue)
            groups.append([])
        groups[-1].append(i)
    c['distinct_residues'] = len(residues)
    anchor = residues[0]
    for residue in residues:
        # The anchor is the minimum residue, so these differences lie in [0,1).
        step = residue-anchor
        c['candidate_rotations'] += 1
        order = _try_rotation(residues, groups, step, c)
        if order is None:
            continue
        start = residue_by_input[order[0]]
        position, wraps, raw = start, 0, []
        for i in order:
            assert position == residue_by_input[i]
            raw.append(integer_parts[i]-wraps)
            position += step
            if position >= 1:
                position -= 1
                wraps += 1
            c['integer_lift_steps'] += 1
        minimum = min(raw)
        coordinates = [v-minimum for v in raw]
        shift = low+scale*(start+minimum)
        assert max(coordinates) <= coordinate_cap
        for j, i in enumerate(order):
            c['certificate_checks'] += 1
            assert y[i] == shift+scale*(coordinates[j]+step*j)
        return finish(dict(shift=shift, scale=scale, alpha=step,
            coordinates=coordinates, permutation=order, certificate_power=max_power+2))
    return finish(None, 'residue multiset is not a consecutive rotation orbit')


def run(x, y, scale, max_power=2):
    """Sort every decorated sum; rejected certificates use comparison sorting."""
    if not x or len(x) != len(y):
        raise ValueError('equal nonempty axes required')
    x, y = [Q2.coerce(v) for v in x], [Q2.coerce(v) for v in y]
    certificate, discovery = discover(y, scale, max_power)
    if certificate is not None:
        d, shift = certificate['scale'], certificate['shift']
        answer, sorting = certified_sort([a/d for a in x], certificate['coordinates'],
            certificate['alpha'], certificate['certificate_power'])
        answer = [(d*value+shift, i, j) for value, i, j in answer]
        return answer, dict(path='unordered_drift', discovery=discovery, sorting=sorting)
    c = Counter()
    sx, sy = _sort(x, c, 'axis'), _sort(y, c, 'axis')
    answer = _sort([(a+b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy)],
                   c, 'fallback')
    c['sum_evaluations'] += len(x)*len(y)
    return answer, dict(path='comparison_fallback', discovery=discovery, sorting=dict(c))


def _check_certificate(y, certificate):
    assert sorted(certificate['permutation']) == list(range(len(y)))
    assert _interval_sign(certificate['scale']) > 0
    assert _interval_sign(certificate['alpha']) >= 0
    assert _interval_sign(1-certificate['alpha']) > 0
    for j, i in enumerate(certificate['permutation']):
        assert isinstance(certificate['coordinates'][j], int)
        assert Q2.coerce(y[i]) == certificate['shift']+certificate['scale']*(
            certificate['coordinates'][j]+certificate['alpha']*j)


def _check_sort(x, y, scale, p=2):
    answer, counts = run(x, y, scale, p)
    sx, sy = sorted(Q2.coerce(v) for v in x), sorted(Q2.coerce(v) for v in y)
    assert answer == sorted((a+b, i, j) for i, a in enumerate(sx) for j, b in enumerate(sy))
    for left, right in zip(answer, answer[1:]):
        sign = _interval_sign(right[0]-left[0])
        assert sign > 0 or sign == 0 and left[1:] < right[1:]
    return counts


def verify():
    grid_checks = promised = full = shuffled = 0
    # Independent finite-group oracle: generate every start/step orbit directly.
    # Every orbit on this rational grid has a grid-valued step (unless n=1).
    for modulus in range(2, 8):
        for n in range(1, 7):
            legal = {tuple(sorted((start+j*step) % modulus for j in range(n)))
                     for start in range(modulus) for step in range(modulus)}
            for values in combinations_with_replacement(range(modulus), n):
                y = [Fraction(v, modulus) for v in values]
                certificate, _ = discover(y, 1, 1)
                assert (certificate is not None) == (values in legal)
                if certificate is not None:
                    _check_certificate(y, certificate)
                grid_checks += 1
    rng = random.Random(1901)
    for n in range(1, 6):
        for coordinates in product((0, 1, n), repeat=n):
            for alpha in (0, Fraction(1, 2), SQRT2, 2):
                scale = Q2(Fraction(1, 10**30), Fraction(1, 7))
                shift = Q2(10**60, -3)
                y = [shift+scale*(a+alpha*j) for j, a in enumerate(coordinates)]
                rng.shuffle(y)
                certificate, _ = discover(y, scale, 1)
                assert certificate is not None
                _check_certificate(y, certificate)
                promised += 1
    for n in range(2, 25):
        for alpha in (0, Fraction(1, 3), Fraction(2, 5), SQRT2, 2):
            d, shift = Q2(3, 1), Q2(-10**40, Fraction(1, 11))
            y = [shift+d*(rng.randrange(n*n+1)+alpha*j) for j in range(n)]
            rng.shuffle(y)
            x = [Q2(Fraction(rng.randrange(-n*n, n*n), 7), i%3) for i in range(n)]
            assert _check_sort(x, y, d)['path'] == 'unordered_drift'
            full += 1
    # Permutation invariance includes rejected inputs, not just promised ones.
    for values in ([0, Fraction(1, 7), SQRT2/4, Fraction(3, 4)],
                   [0, 0, Fraction(1, 2), Fraction(1, 2)],
                   [6, 5, 0, 0]):
        outcomes = set()
        for y in permutations(values):
            certificate, _ = discover(y, 1, 1)
            outcomes.add(certificate is not None)
            if certificate is not None:
                _check_certificate(y, certificate)
            shuffled += 1
        assert len(outcomes) == 1
        _check_sort([0, 1, SQRT2, -7], values, 1, 1)
        full += 1
    # A defect test alone is insufficient: one isolated vertex plus two cycles.
    residues = [Q2(Fraction(v, 10)) for v in (0, 2, 4, 5, 7)]
    c = Counter()
    assert _try_rotation(residues, [[i] for i in range(5)], Q2(Fraction(1, 2)), c) is None
    assert c['defect_rejections'] == 0 and c['traversal_rejections'] == 1
    # Relaxed acceptance is not membership at B=4: any ordering places the
    # entry 10 next to a zero, exceeding the original consecutive gap bound 6.
    certificate, _ = discover([0, 0, 0, 10], 1, 1)
    assert certificate is not None and max(certificate['coordinates']) == 10
    invalid = 0
    for args in (([], 1), ([0, 1], 0), ([0, 1], -1), ([0.0, 1], 1), ([0, 1], 1, 0)):
        try:
            discover(*args)
        except (ValueError, TypeError):
            invalid += 1
        else:
            raise AssertionError('invalid input accepted')
    return dict(finite_group_multisets=grid_checks, shuffled_promised_cases=promised,
        full_sort_checks=full, permutation_invariance_checks=shuffled,
        disconnected_cycle_rejection=True, relaxed_acceptance_example=True,
        invalid_inputs_rejected=invalid)


def experiment():
    rng, rows = random.Random(1902), []
    for n in (16, 32, 64, 128):
        x = [Fraction(rng.randrange(-n*n, n*n), 11) for _ in range(n)]
        d = Q2(Fraction(1, 7), 1)
        families = {
            'shuffled_irrational_drift': [Q2(10**40, -1)+d*(j*j+SQRT2*j) for j in range(n)],
            'shuffled_repeated_residues': [d*(rng.randrange(n*n+1)+Fraction(2, 5)*j)
                                         for j in range(n)],
            'nonorbit_residues': [d*Q2(j*j, j*j*j) for j in range(n)],
        }
        for name, y in families.items():
            rng.shuffle(y)
            counts = _check_sort(x, y, d, 4 if name == 'nonorbit_residues' else 2)
            rows.append(dict(n=n, family=name, path=counts['path'],
                output_entries=n*n, discovery=counts['discovery']))
    return dict(seed=1902, timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run exact checks (also the default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
