"""Classical stable-radix bypass for a polynomial-span affine integer axis.

Status: elementary restricted algorithm; no novelty claim.

Let X and Y each contain n exact real values. Fix a positive constant integer
p. Suppose a positive step d is supplied or found by the tested candidate
rule, and the sorted Y satisfies

    Y_j = Y_0 + d*b_j,    b_j integer,    0<=b_j<=n^p.

**Theorem.** On a random-access machine with unit-cost exact real arithmetic,
comparisons and bounded-integer array indices, all n^2 decorated sums can be
sorted in O_p(n^2) time and O_p(n^2) auxiliary space. The algorithm does not
evaluate floor on a real number. Constant Y is handled directly.

The polynomial bound is on the dimensionless integer coordinates b_j, not
the magnitudes of X, Y, their offsets or the real scale d. The dependence on
p matters: letting p grow with the instance does not give a uniform quadratic
bound. This is not a comparison-only sorting routine for arbitrary unrelated
keys; counting-array operations on certified small integer digits are part
of the stated model. The repository's other bounded-index algorithms use
the same random-access convention.

### 1.1 Certification and input quotients are charged

Sort both axes. Check Y's span is at most n^p*d. For each Y_j-Y_0, binary
search integers 0,...,n^p to find its candidate quotient, then check exact
equality. This costs O_p(n log(n+1)); rejection gives no assertion that
another step would fail. The executable's automatic candidate is the smallest
positive adjacent gap. For example, Y=[0,2,5,9] rejects this candidate d=2
but succeeds with supplied d=1. No complete real-lattice discovery oracle is
assumed.

Write L=b_(n-1). Split sorted X at consecutive gaps at least (L+1)d.
Since Y's span is Ld, the resulting cluster outputs are strictly separated.
For a cluster of size s and first value o, its span is less than (s-1)(L+1)d.
Bounded binary search therefore finds

    X_i-o = q_i*d+r_i,    0<=r_i<d,    0<=q_i<s(L+1),

in O_p(log(n+1)) work per row. Sort the pairs (r_i,i) once per cluster.
Every sum is now

    X_i+Y_j = o+Y_0 + (q_i+b_j)*d + r_i.

Thus the desired key order is `(q_i+b_j, r_i, i, j)`. The integer coordinate
K=q_i+b_j is less than s(L+1), using the sharper cluster-span bound above.
For n>=2, all such coordinates fit in p+2 base-n digits, since

    s(L+1) <= n(n^p+1) < n^(p+2).

### 1.2 No per-output floor or digit extraction

Precompute base-n digit arrays for the n values b_j and the n cluster
quotients q_i. Each digit is found by binary search on 0,...,n-1 followed
by subtraction, using O_p(n log(n+1)) work altogether. These are searches
on already bounded integers. The only integer division in their implementation
is midpoint selection in the bounded searches.

Generate records in (r_i,i) order and then increasing j. Form the p+2 digits
of K=q_i+b_j by ordinary digitwise addition with carry: O_p(1) operations per
output record. Apply stable counting sort from the least significant digit
to the most significant digit. Each counting array has n entries; the full
integer coordinate universe, which may have size about n^(p+1), is never
allocated or scanned.

Stability preserves (r_i,i,j) order for equal K. Therefore the resulting
order is exactly the desired decorated numeric order, including all ties.
After a cluster is sorted, append it to the output; clusters need no merge.

Each pass on a cluster costs O(sn+n). There are at most n clusters and
p+2 passes, so all passes together cost O_p(n^2). Input sorting, searches
and remainder sorting cost O_p(n log(n+1)); records and final output cost
O_p(n^2). This proves the stated total bound and storage bound.

### 1.3 What this resolves

For Y_j=j^2, choose d=1 and p=2. Its chord overlap parameter is Theta(n),
but its full sumset with arbitrary X sorts in O(n^2) by the construction
above. The same conclusion applies to arbitrary, possibly nonconvex integer
coordinates in a polynomial range, after exact certification. Convexity is
not needed by this method.

The stable integer-sorting step is standard. See the original course materials
by Demaine, Ku and Solomon, MIT 6.006 (2020),
[Recitation 5](https://ocw.mit.edu/courses/6-006-introduction-to-algorithms-spring-2020/cda4cc0c0e626bfbd30bc15fb78c3994_MIT6_006S20_r05.pdf).
The contribution of this note to the investigation is the explicit reduction
from one arbitrary real axis, with all coordinate discovery and digit work
charged. No novelty claim is made for this elementary restricted case.

Run from the repository root: python3 -m xy.sumset_lattice --verify
The code below uses exact integers/Fractions; rational bit complexity is
separate from the unit-cost theorem above.
"""
import argparse
import json
import random
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement

from .sumset_runs import _sort


def _counters():
    names = ('axis_comparisons axis_writes step_comparisons step_subtractions '
             'span_comparisons lattice_probes lattice_products lattice_checks '
             'lattice_subtractions separation_comparisons separation_subtractions '
             'quotient_probes quotient_products quotient_subtractions '
             'residue_arithmetic residue_comparisons residue_writes clusters '
             'digit_search_comparisons digit_search_products digit_remainder_updates '
             'digit_additions carry_tests digit_writes radix_passes '
             'count_initializations count_increments prefix_steps radix_scatter_writes '
             'record_writes sum_evaluations output_writes')
    return Counter({name: 0 for name in names.split()})


def _quotient(offset, step, upper, c, stage):
    """Find q with q*step <= offset < (q+1)*step, knowing q < upper."""
    lo, hi = 0, upper
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        c[stage + '_probes'] += 1
        c[stage + '_products'] += 1
        if mid * step <= offset:
            lo = mid
        else:
            hi = mid
    return lo


def _digits(value, base, powers, c):
    """Base-b digits, least significant first, by bounded integer comparisons.

    Called only on O(n) input coordinates, never on the n^2 output keys.
    This avoids needing unit-cost division/extraction of arbitrary real keys.
    """
    digits = [0] * len(powers)
    for position in range(len(powers) - 1, -1, -1):
        unit = powers[position]
        lo, hi = 0, base
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            c['digit_search_comparisons'] += 1
            c['digit_search_products'] += 1
            if mid * unit <= value:
                lo = mid
            else:
                hi = mid
        digits[position] = lo
        value -= lo * unit
        c['digit_remainder_updates'] += 1
        c['digit_writes'] += 1
    assert value == 0
    return digits


def _add_digits(a, b, base, c):
    answer, carry = [], 0
    for left, right in zip(a, b):
        value = left + right + carry
        c['digit_additions'] += 1
        c['carry_tests'] += 1
        carry = int(value >= base)
        answer.append(value - carry * base)
        c['digit_writes'] += 1
    assert carry == 0
    return answer


def _stable_radix(records, base, digits, c):
    for position in range(digits):
        counts = [0] * base
        c['radix_passes'] += 1
        c['count_initializations'] += base
        for record in records:
            counts[record[0][position]] += 1
            c['count_increments'] += 1
        total = 0
        for value in range(base):
            count = counts[value]
            counts[value] = total
            total += count
            c['prefix_steps'] += 1
        out = [None] * len(records)
        for record in records:
            digit = record[0][position]
            out[counts[digit]] = record
            counts[digit] += 1
            c['radix_scatter_writes'] += 1
        records = out
    return records


def run(x, y, step=None, max_power=2):
    """Return (sorted decorated sums, counters), or (None, rejection counters).

    Certify Y_j=Y_0+b_j*step, integers 0<=b_j<=n**max_power.
    With no supplied step, try the smallest positive sorted adjacent gap.
    That candidate is sufficient, not a complete lattice-discovery algorithm.
    max_power is a fixed positive integer for the quadratic-time theorem.
    """
    if not x or len(x) != len(y):
        raise ValueError('equal nonempty axes required')
    if not isinstance(max_power, int) or max_power < 1:
        raise ValueError('max_power must be a positive integer')
    if not all(isinstance(v, (int, Fraction)) for v in list(x) + list(y)):
        raise TypeError('use integers or Fractions for exact certification')
    if step is not None:
        if not isinstance(step, (int, Fraction)) or step <= 0:
            raise ValueError('supplied step must be an exact positive rational')
        step = Fraction(step)
    return _run_exact([Fraction(v) for v in x], [Fraction(v) for v in y],
                      step, max_power)


def _run_exact(x, y, step, max_power):
    """Internal field-generic core; caller supplies validated exact operands.

    The public rational API remains unchanged. The rank-two reduction calls
    this core on exact Q2 remainders, using only field operations/order.
    """
    c = _counters()
    x = _sort(list(x), c, 'axis')
    y = _sort(list(y), c, 'axis')
    n, answer = len(x), []
    supplied = step is not None

    def finish(accepted, reason=None, lattice_span=None, digit_count=0):
        c['total_value_comparisons'] = sum(c[name] for name in (
            'axis_comparisons', 'step_comparisons', 'span_comparisons',
            'lattice_probes', 'lattice_checks', 'separation_comparisons',
            'quotient_probes', 'residue_comparisons'))
        return (answer if accepted else None), dict(
            accepted=accepted, rejection=reason, step=None if step is None else str(step),
            step_supplied=supplied, max_power=max_power, lattice_span=lattice_span,
            base=max(n, 2), digits=digit_count, **c)

    if y[-1] == y[0]:
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                answer.append((a + b, i, j))
                c['sum_evaluations'] += 1
                c['output_writes'] += 1
        return finish(True, lattice_span=0)
    if step is None:
        for j in range(1, n):
            gap = y[j] - y[j - 1]
            c['step_subtractions'] += 1
            c['step_comparisons'] += 1
            if gap > 0:
                if step is not None:
                    c['step_comparisons'] += 1
                if step is None or gap < step:
                    step = gap
    limit = n ** max_power
    c['span_comparisons'] += 1
    if y[-1] - y[0] > limit * step:
        return finish(False, 'candidate lattice span exceeds n**max_power')
    coordinates = []
    for value in y:
        offset = value - y[0]
        c['lattice_subtractions'] += 1
        coordinate = _quotient(offset, step, limit + 1, c, 'lattice')
        c['lattice_checks'] += 1
        c['lattice_products'] += 1
        if coordinate * step != offset:
            return finish(False, 'candidate step does not divide every offset')
        coordinates.append(coordinate)
    span = coordinates[-1]
    digit_count, base = max_power + 2, n
    powers = [base ** k for k in range(digit_count)]
    y_digits = [_digits(b, base, powers, c) for b in coordinates]
    separation, start = (span + 1) * step, 0
    for end in range(1, n + 1):
        if end < n:
            c['separation_comparisons'] += 1
            c['separation_subtractions'] += 1
            if x[end] - x[end - 1] < separation:
                continue
        c['clusters'] += 1
        size, origin = end - start, x[start]
        residues, q_digits = [], []
        for i in range(start, end):
            offset = x[i] - origin
            c['quotient_subtractions'] += 1
            q = _quotient(offset, step, size * (span + 1), c, 'quotient')
            residues.append((offset - q * step, i))
            c['residue_arithmetic'] += 2
            q_digits.append(_digits(q, base, powers, c))
        residues = _sort(residues, c, 'residue')
        records = []
        # Equal integer keys must retain (remainder, row, column) order.
        for _, i in residues:
            for j in range(n):
                digits = _add_digits(q_digits[i - start], y_digits[j], base, c)
                records.append((digits, i, j))
                c['record_writes'] += 1
        for _, i, j in _stable_radix(records, base, digit_count, c):
            answer.append((x[i] + y[j], i, j))
            c['sum_evaluations'] += 1
            c['output_writes'] += 1
        start = end
    return finish(True, lattice_span=span, digit_count=digit_count)


def _expected(x, y):
    return sorted((a + b, i, j) for i, a in enumerate(sorted(x))
                  for j, b in enumerate(sorted(y)))


def verify():
    full = digit_checks = stable_checks = 0
    for n in range(1, 5):
        for coefficients in combinations_with_replacement((0, 1, 3, 7), n):
            for step in (Fraction(1), Fraction(3, 7)):
                y = [-11 + step * value for value in coefficients]
                for x in combinations_with_replacement((-10, -1, 0, Fraction(1, 5), 10), n):
                    answer, c = run(x[::-1], y[::-1], step=step, max_power=3)
                    assert c['accepted']
                    assert answer == _expected(x, y)
                    assert c['sum_evaluations'] == c['output_writes'] == n * n
                    assert c['radix_scatter_writes'] == n * n * c['digits']
                    assert c['digit_additions'] == n * n * c['digits']
                    assert c['count_initializations'] <= n * n * c['digits']
                    full += 1
    rng = random.Random(1812)
    for base in range(2, 13):
        powers = [base ** k for k in range(5)]
        for _ in range(80):
            a, b = rng.randrange(base ** 4), rng.randrange(base ** 4)
            c = _counters()
            da, db = _digits(a, base, powers, c), _digits(b, base, powers, c)
            dc = _add_digits(da, db, base, c)
            assert dc == [((a + b) // power) % base for power in powers]
            digit_checks += 1
        values = [rng.randrange(base ** 3) for _ in range(80)]
        records = [(_digits(value, base, powers, _counters()), index, 0)
                   for index, value in enumerate(values)]
        actual = _stable_radix(records, base, len(powers), _counters())
        assert [r[1] for r in actual] == sorted(range(len(values)), key=lambda k: values[k])
        stable_checks += 1
    random_checks = 0
    for n in range(3, 35):
        for scale in (Fraction(1, 10**20), Fraction(10**20, 3)):
            x = [Fraction(rng.randrange(-n*n, n*n), rng.randrange(1, 8)) for _ in range(n)]
            y = [Fraction(-10**40) + scale * rng.randrange(n*n + 1) for _ in range(n)]
            answer, c = run(x, y, step=scale)
            assert c['accepted'] and answer == _expected(x, y)
            random_checks += 1
    # Existence of another lattice does not imply the automatic candidate works.
    y = [0, 2, 5, 9]
    answer, c = run([0, 0, 1, 3], y)
    assert answer is None and not c['accepted']
    answer, c = run([0, 0, 1, 3], y, step=1)
    assert c['accepted'] and answer == _expected([0, 0, 1, 3], y)
    rejected = 1
    for n in range(3, 20):
        for y in ([j + Fraction(j*j, 8*n*n) for j in range(n)],
                  list(range(n - 1)) + [n**3]):
            answer, c = run(list(range(n)), y)
            assert answer is None and not c['accepted']
            assert c['output_writes'] == c['record_writes'] == 0
            rejected += 1
    return dict(exact_full_sort_checks=full, digit_addition_checks=digit_checks,
                stable_radix_checks=stable_checks, scale_checks=random_checks,
                rejected_candidates=rejected, alternate_step_recovery_checks=1)


def experiment():
    from .sumset_monotone_gaps import run as monotone_sort
    rng, rows = random.Random(1813), []
    for n in (16, 32, 64, 128):
        x = [Fraction(rng.randrange(-n*n, n*n), 13) for _ in range(n)]
        families = {
            'broad_convex': (x, [j*j for j in range(n)], None),
            'broad_concave': (x, [j*(2*n-j) for j in range(n)], 1),
            'irregular_integer_y': (x, [rng.randrange(n*n + 1) for _ in range(n)], 1),
            'huge_x_separation': ([Fraction(10**40*i) for i in range(n)], [j*j for j in range(n)], None),
            'ties_and_flat_prefix': ([Fraction(i // 3) for i in range(n)], [0]*(n-1)+[n*n], 1),
        }
        for family, (a, b, step) in families.items():
            answer, c = run(a, b, step=step)
            assert c['accepted'] and answer == _expected(a, b)
            row = dict(n=n, family=family, **c)
            if family in ('broad_convex', 'broad_concave', 'ties_and_flat_prefix'):
                previous, pc = monotone_sort(a, b)
                assert previous == answer
                row['monotone_overlap_cap'] = pc['overlap_cap']
                row['monotone_peak_live_levels'] = pc['peak_live_levels']
                row['monotone_value_comparisons'] = pc['total_value_comparisons']
            rows.append(row)
    return dict(seed=1813, timings_recorded=False, rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps(dict(verification=verify(), diagnostics=experiment()), indent=2))
