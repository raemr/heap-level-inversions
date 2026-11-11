"""Rigorous enclosure of the arbitrary-swap limit; standard library only.

Uses exact integer fixed-point intervals, rational hypoexponential coefficients,
explicit cycle constructions, and a deterministic coarsening bound. No LP solver
or floating-point arithmetic participates in the certificate.

Run: python3 repair_certificate.py --verify > repair/results/repair-certificate.json
"""
import argparse
from fractions import Fraction
import json


class FixedIntervals:
    def __init__(self, bits):
        self.bits = bits
        self.scale = 1 << bits

    def fraction(self, value):
        numerator = value.numerator * self.scale
        denominator = value.denominator
        return (numerator // denominator, -((-numerator) // denominator))

    def add(self, a, b):
        return a[0] + b[0], a[1] + b[1]

    def subtract(self, a, b):
        return a[0] - b[1], a[1] - b[0]

    def multiply(self, a, b):
        products = [x * y for x in a for y in b]
        return min(products) // self.scale, -((-max(products)) // self.scale)

    def divide_power_two(self, a, power):
        denominator = 1 << power
        return a[0] // denominator, -((-a[1]) // denominator)

    @staticmethod
    def clip(a, lower, upper):
        result = max(a[0], lower), min(a[1], upper)
        assert result[0] <= result[1], ('empty interval', a, lower, upper)
        return result


class PathCDF:
    def __init__(self, cutoff, bits):
        assert bits > cutoff
        self.cutoff = cutoff
        self.interval = FixedIntervals(bits)
        self.rates = [(1 << (j + 1)) - 1 for j in range(cutoff + 1)]
        self.coefficients = {}
        self.powers = {}

    def coefficients_from(self, s):
        if s not in self.coefficients:
            values = []
            for j in range(s, self.cutoff + 1):
                value = Fraction(1)
                for k in range(s, self.cutoff + 1):
                    if k != j:
                        value *= Fraction(self.rates[k], self.rates[k] - self.rates[j])
                values.append(value)
            self.coefficients[s] = values
        return self.coefficients[s]

    def powers_at(self, t):
        if t not in self.powers:
            scale = self.interval.scale
            assert t <= self.interval.bits
            base = scale - (1 << (self.interval.bits - t))
            base = (base, base)
            values = [base]
            # lambda_(j+1)=2*lambda_j+1, hence b^lambda_(j+1)=(b^lambda_j)^2*b.
            for j in range(self.cutoff):
                square = self.interval.multiply(values[-1], values[-1])
                values.append(self.interval.multiply(square, base))
            self.powers[t] = values
        return self.powers[t]

    def finite(self, s, t):
        scale = self.interval.scale
        if t == 0:
            return scale, scale
        powers = self.powers_at(t)
        survival = (0, 0)
        for j, coefficient in enumerate(self.coefficients_from(s), s):
            term = self.interval.multiply(self.interval.fraction(coefficient), powers[j])
            survival = self.interval.add(survival, term)
        return self.interval.clip(self.interval.subtract((scale, scale), survival), 0, scale)

    def infinite(self, s, t):
        finite = self.finite(s, t)
        if t == 0:
            return finite
        error = self.rates[s] * (1 << (self.interval.bits - self.cutoff))
        # Adding the independent positive path tail only decreases its CDF.
        return max(0, finite[0] - error), finite[1]


def matrix_intervals(K, cutoff, bits):
    assert 0 <= K < cutoff < bits
    cdf = PathCDF(cutoff, bits)
    iv = cdf.interval
    scale = iv.scale
    q = K + 2
    p = [scale >> (s + 1) for s in range(K + 1)] + [scale >> (K + 1)]
    a = [[(0, 0)] * q for _ in range(q)]
    for s in range(K + 1):
        F = [cdf.infinite(s, t) for t in range(K + 2)]
        for t in range(K + 1):
            difference = iv.subtract(F[t], F[t + 1])
            entry = iv.divide_power_two(difference, s + 1)
            a[s][t] = iv.clip(entry, 0, min(p[s], p[t]))
        total = (sum(x[0] for x in a[s]), sum(x[1] for x in a[s]))
        a[s][-1] = iv.clip(iv.subtract((p[s], p[s]), total), 0, min(p[s], p[-1]))
    for t in range(K + 1):
        total = (sum(a[s][t][0] for s in range(K + 1)),
                 sum(a[s][t][1] for s in range(K + 1)))
        a[-1][t] = iv.clip(iv.subtract((p[t], p[t]), total), 0, min(p[-1], p[t]))
    total = (sum(x[0] for x in a[-1]), sum(x[1] for x in a[-1]))
    a[-1][-1] = iv.clip(iv.subtract((p[-1], p[-1]), total), 0, p[-1])
    return a, p


def structured_witness(a, p):
    """Construct a balanced rational matrix from 2-cycles and interval cycles.

    All entries and cycle amounts are integers in the same fixed-point scale.
    No sign pattern of the true matrix is assumed. Any mismatch is charged
    through the explicitly bounded L1 distance.
    """
    q = len(a)
    mid = [[(lo + hi) // 2 for lo, hi in row] for row in a]
    R = [[0] * q for _ in range(q)]
    cycle_cost = 0
    cycles = []
    for i in range(q):
        for j in range(i + 1, q):
            amount = min(mid[i][j], mid[j][i])
            if amount:
                R[i][j] += amount
                R[j][i] += amount
                cycle_cost += amount
                cycles.append(([i, j], amount))
            if j >= i + 2:
                amount = max(mid[i][j] - mid[j][i], 0)
                if amount:
                    R[i][j] += amount
                    for k in range(j, i, -1):
                        R[k][k - 1] += amount
                    cycle_cost += (j - i) * amount
                    cycles.append(([i] + list(range(j, i, -1)), amount))
    for i in range(q):
        R[i][i] = p[i] - sum(R[i])
        assert R[i][i] >= 0, ('negative witness diagonal', i)
    assert [sum(row) for row in R] == p
    assert [sum(R[i][j] for i in range(q)) for j in range(q)] == p
    downward = sum(R[i][j] for i in range(q) for j in range(i))
    assert downward == cycle_cost
    # Rebuild off-diagonal entries independently from the recorded cycles.
    rebuilt = [[0] * q for _ in range(q)]
    for cycle, amount in cycles:
        for i, j in zip(cycle, cycle[1:] + cycle[:1]):
            rebuilt[i][j] += amount
    assert all(rebuilt[i][j] == R[i][j] for i in range(q) for j in range(q) if i != j)
    l1_bound = sum(max(abs(R[i][j] - a[i][j][0]), abs(R[i][j] - a[i][j][1]))
                   for i in range(q) for j in range(q))
    return R, cycle_cost, l1_bound, cycles


def decimal_outward(value, digits, upper=False):
    denominator = 10 ** digits
    scaled = value * denominator
    num = -((-scaled.numerator) // scaled.denominator) if upper else scaled.numerator // scaled.denominator
    whole, part = divmod(num, denominator)
    return str(whole) + '.' + str(part).zfill(digits)


def certificate(K=32, cutoff=96, bits=256, digits=12, include_witness=True):
    intervals, p = matrix_intervals(K, cutoff, bits)
    R, cost, error, cycles = structured_witness(intervals, p)
    scale = 1 << bits
    q = K + 2
    down_lo = sum(intervals[i][j][0] for i in range(q) for j in range(i))
    down_hi = sum(intervals[i][j][1] for i in range(q) for j in range(i))
    lower = Fraction(down_lo, scale)
    upper_finite = Fraction(cost, scale) + Fraction(error, 2 * scale)
    tail = Fraction(1, 1 << (K + 2))
    upper = upper_finite + tail
    assert lower <= upper_finite <= upper
    mu_lower = 1 - Fraction(sum(intervals[s][s][1] for s in range(K + 1)) + p[-1], scale)
    mu_upper = 1 - Fraction(sum(intervals[s][s][0] for s in range(K + 1)), scale)
    out = {'K': K, 'path_cutoff': cutoff, 'fixed_point_bits': bits,
           'swap_limit': {'lower_exact': str(lower), 'upper_exact': str(upper),
                          'lower_decimal': decimal_outward(lower, digits),
                          'upper_decimal': decimal_outward(upper, digits, True),
                          'width_exact': str(upper - lower)},
           'misplaced_limit': {'lower_exact': str(mu_lower), 'upper_exact': str(mu_upper),
                               'lower_decimal': decimal_outward(mu_lower, digits),
                               'upper_decimal': decimal_outward(mu_upper, digits, True)},
           'finite_cost_upper_exact': str(upper_finite),
           'witness_cost_exact': str(Fraction(cost, scale)),
           'matrix_l1_error_bound_exact': str(Fraction(error, scale)),
           'coarsening_error_bound_exact': str(tail),
           'downward_mass_finite_interval': [str(Fraction(down_lo, scale)), str(Fraction(down_hi, scale))],
           'certification': 'exact integer/rational arithmetic with proved path and level tails; assumes the repair-limit theorem',
           'witness_cycle_count': len(cycles)}
    if include_witness:
        out['fixed_point_scale'] = str(scale)
        out['matrix_entry_intervals'] = intervals
        out['witness_matrix'] = R
        out['witness_cycles'] = [{'vertices': cycle, 'amount_numerator': amount} for cycle, amount in cycles]
    return out


def verify():
    # Exact rational direct evaluations independently validate all interval ops
    # and signs used in the small finite-path CDFs.
    iv = FixedIntervals(128)
    values = [Fraction(-7, 3), Fraction(-1, 5), Fraction(0), Fraction(2, 7), Fraction(5, 2)]
    for a in values:
        for b in values:
            for interval, exact in ((iv.add(iv.fraction(a), iv.fraction(b)), a + b),
                                    (iv.subtract(iv.fraction(a), iv.fraction(b)), a - b),
                                    (iv.multiply(iv.fraction(a), iv.fraction(b)), a * b)):
                assert Fraction(interval[0], iv.scale) <= exact <= Fraction(interval[1], iv.scale)
    cdf = PathCDF(8, 192)
    checks = 0
    for s in range(5):
        for t in range(1, 6):
            base = 1 - Fraction(1, 1 << t)
            exact = 1 - sum(c * base ** cdf.rates[j] for j, c in enumerate(cdf.coefficients_from(s), s))
            lo, hi = cdf.finite(s, t)
            assert Fraction(lo, cdf.interval.scale) <= exact <= Fraction(hi, cdf.interval.scale)
            checks += 1
    mixture_checks = 0
    for h in range(1, 9):
        finite_cdf = PathCDF(h, 192)
        n = (1 << (h + 1)) - 1
        for t in (1, 2, 3):
            endpoints = [finite_cdf.finite(s, t) for s in range(h + 1)]
            lo = sum(Fraction((1 << (h - s)) * endpoints[s][0], n * finite_cdf.interval.scale)
                     for s in range(h + 1))
            hi = sum(Fraction((1 << (h - s)) * endpoints[s][1], n * finite_cdf.interval.scale)
                     for s in range(h + 1))
            assert lo <= Fraction(1, 1 << t) <= hi
            mixture_checks += 1
    # Direct small integer optimal distances verify the explicit witness and
    # its downward-token lower bound without a floating-point solver.
    from repair.arbitrary_swaps import distance_from_matrix
    matrices = [[[0, 2], [2, 0]], [[0, 0, 2], [2, 0, 0], [0, 2, 0]],
                [[0, 1, 2, 0], [3, 0, 0, 1], [0, 3, 0, 0], [0, 0, 1, 0]]]
    for a in matrices:
        p = [sum(row) for row in a]
        assert p == [sum(a[i][j] for i in range(len(a))) for j in range(len(a))]
        intervals = [[(x, x) for x in row] for row in a]
        R, cost, error, cycles = structured_witness(intervals, p)
        flat_R = tuple(x for row in R for x in row)
        flat_A = tuple(x for row in a for x in row)
        assert distance_from_matrix(flat_R) == cost
        assert abs(distance_from_matrix(flat_A) - cost) <= Fraction(error, 2)
    a = certificate(6, 48, 192, include_witness=False)
    b = certificate(6, 56, 256, include_witness=False)
    alo, ahi = [Fraction(a['swap_limit'][x]) for x in ('lower_exact', 'upper_exact')]
    blo, bhi = [Fraction(b['swap_limit'][x]) for x in ('lower_exact', 'upper_exact')]
    assert max(alo, blo) <= min(ahi, bhi)
    return {'rational_interval_operation_pairs': len(values) ** 2,
            'exact_finite_path_cdf_checks': checks,
            'finite_mixture_identity_interval_checks': mixture_checks,
            'integer_cycle_witness_checks': len(matrices),
            'independent_precision_settings': [[6, 48, 192], [6, 56, 256]]}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify', action='store_true')
    ap.add_argument('--levels', type=int, default=32)
    ap.add_argument('--cutoff', type=int, default=96)
    ap.add_argument('--bits', type=int, default=256)
    ap.add_argument('--digits', type=int, default=12)
    ap.add_argument('--summary-only', action='store_true')
    args = ap.parse_args()
    checks = verify() if args.verify else None
    result = certificate(args.levels, args.cutoff, args.bits, args.digits, not args.summary_only)
    result['checks'] = checks
    print(json.dumps(result, indent=2))
