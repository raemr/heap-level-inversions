"""All-height transport sign certificate; exact rational intervals only.

Run python3 transport_sign.py --verify. See notes/transport-sign.md.
"""
import argparse
from fractions import Fraction as Q
import json
from repair.repair_certificate import FixedIntervals, PathCDF, decimal_outward


def exp_minus(iv, x, terms):
    """Alternating Taylor bounds on [0,1], then outward-rounded squaring."""
    assert x >= 0
    shift = 0
    while x > 1:
        x /= 2
        shift += 1
    term = partial = Q(1)
    for k in range(1, terms + 1):
        term *= -x / k
        partial += term
    adjacent = partial + term * (-x) / (terms + 1)
    value = (iv.fraction(min(partial, adjacent))[0],
             iv.fraction(max(partial, adjacent))[1])
    for _ in range(shift):
        value = iv.multiply(value, value)
    return value


class DyadicPath:
    def __init__(self, cutoff, bits, terms):
        self.cutoff, self.terms = cutoff, terms
        self.iv = FixedIntervals(bits)
        self.coefficients = []
        for j in range(cutoff + 1):
            c = Q(1)
            for k in range(cutoff + 1):
                if k != j:
                    c *= Q(2**k, 2**k - 2**j)
            self.coefficients.append(c)

    def cdf(self, t):
        iv = self.iv
        power = exp_minus(iv, t, self.terms)
        survival = (0, 0)
        for j, c in enumerate(self.coefficients):
            if j:
                power = iv.multiply(power, power)
            survival = iv.add(survival, iv.multiply(iv.fraction(c), power))
        finite = iv.subtract((iv.scale, iv.scale), survival)
        # Tail mean 2^-cutoff; density of retained path at most 1.
        return max(0, finite[0] - (iv.scale >> self.cutoff)), min(iv.scale, finite[1])


def certify(bits=256, cutoff=96, terms=90):
    path = DyadicPath(cutoff, bits, terms)
    iv = path.iv
    rows = []
    for gap in range(2, 6):
        x, u = Q(1, 16), Q(1, 2**gap)
        forward = iv.subtract(path.cdf(2*u*(1-x/2)), path.cdf(u/(1-x*u/2)))
        reverse = iv.multiply(iv.fraction(u), iv.subtract(
            (iv.scale, iv.scale), path.cdf((1-x*u/2)/u)))
        rows.append({'heights': 'i>=4', 'gap': gap,
                     'interval': iv.subtract(forward, reverse)})
    original = PathCDF(cutoff, bits)
    for i in range(4):
        for gap in range(2, 6):
            j = i + gap
            forward = iv.subtract(original.infinite(i, j), original.infinite(i, j+1))
            reverse = iv.divide_power_two(iv.subtract(
                original.infinite(j, i), original.infinite(j, i+1)), gap)
            rows.append({'heights': i, 'gap': gap,
                         'interval': iv.subtract(forward, reverse)})
    # Global normalized margins used in localization; large gaps use L_g/2.
    margins = {2: Q(1, 1000), 3: Q(1, 2500),
               4: Q(3, 500000), 5: Q(1, 20000000)}
    for row in rows:
        lo, hi = (Q(v, iv.scale) for v in row.pop('interval'))
        assert lo > margins[row['gap']]
        row.update(lower_exact=str(lo), upper_exact=str(hi),
                   lower_decimal=decimal_outward(lo, 12),
                   upper_decimal=decimal_outward(hi, 12, True))
    # e>8/3 implies exp(127/2)>2^53*10^10, hence L_6>2U_6.
    assert 8**63 > 3**63 * 2**53 * 10**10
    return {'bits': bits, 'path_cutoff': cutoff, 'Taylor_terms': terms,
            'status': 'certified rational inequalities; analytic infinite-domain reduction in note',
            'normalized_margins': {str(k): str(v) for k, v in margins.items()},
            'large_gap_base_check': True, 'inequalities': rows}


def verify():
    first = certify(192, 64, 64)
    second = certify()
    for a, b in zip(first['inequalities'], second['inequalities']):
        assert max(Q(a['lower_exact']), Q(b['lower_exact'])) <= min(
            Q(a['upper_exact']), Q(b['upper_exact']))
    return {'settings': [first, second], 'inequalities_per_setting': 20}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    print(json.dumps(verify() if args.verify else certify(), indent=2))
