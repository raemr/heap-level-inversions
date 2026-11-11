"""Certify the variance coefficient using a recursive Laplace calculation."""
import argparse
import json
from fractions import Fraction

from inversions.mean_products import outward_decimal
from inversions.variance_limit import tail_bound


class Dyadic:
    """Outward-rounded intervals with integer endpoints on a fixed grid."""
    def __init__(self, bits):
        self.scale = 1 << bits
        self.zero = (0, 0)
        self.one = (self.scale, self.scale)

    @staticmethod
    def add(x, y):
        return x[0]+y[0], x[1]+y[1]

    @staticmethod
    def neg(x):
        return -x[1], -x[0]

    def mul(self, x, y):
        values = [a*b for a in x for b in y]
        return min(values)//self.scale, -((-max(values))//self.scale)

    @staticmethod
    def ratio(x, numerator, denominator):
        if denominator < 0:
            numerator, denominator = -numerator, -denominator
        if denominator == 0:
            raise ZeroDivisionError
        low, high = sorted((x[0]*numerator, x[1]*numerator))
        return low//denominator, -((-high)//denominator)


class Rational:
    """Same arithmetic interface, for exact small-case comparisons."""
    zero, one = Fraction(0), Fraction(1)
    add = staticmethod(lambda x, y: x+y)
    neg = staticmethod(lambda x: -x)
    mul = staticmethod(lambda x, y: x*y)
    ratio = staticmethod(lambda x, a, b: x*Fraction(a, b))


def recursive_variance(K, L, arithmetic, weight=None):
    """Compute v_K,L in O(K L^2 + L^2) arithmetic operations.

    Coefficient matrices represent conditional covariances after a common
    incoming shift; scalar constants can be dropped without changing variance.
    """
    if not 0 <= K < L:
        raise ValueError('Require 0 <= K < L')
    op = arithmetic
    rates = [2**(j+1)-1 for j in range(L+1)]
    size = L+1
    survival = [[op.zero]*size for _ in range(size)]
    for k, rate in enumerate(rates):
        coefficient = op.one
        for j in range(k+1, size):
            coefficient = op.ratio(coefficient, rates[j], rates[j]-rate)
        survival[k][k] = coefficient
        for s in range(k-1, -1, -1):
            coefficient = op.ratio(coefficient, rates[s], rates[s]-rate)
            survival[s][k] = coefficient

    shifts = []
    for rate in rates:
        shift = op.one
        for j in range(K+1, size):
            shift = op.ratio(shift, rates[j], rates[j]+rate)
        shifts.append(shift)

    # b_0,k = sum_{s>0} p_s A_s,k, then update the two terms crossing r.
    b = []
    for k in range(size):
        value = op.zero
        for s in range(1, k+1):
            value = op.add(value, op.ratio(survival[s][k], 1, 2**(s+1)))
        b.append(value)
    means = [op.zero]*size
    # Only the upper triangle is needed; off-diagonal entries are counted twice.
    covariances = [[op.zero]*(size-a) for a in range(size)]
    for height in range(K+1):
        if weight is not None:
            # The old fast update below remains unchanged for unit weights.
            b = []
            for a in range(size):
                value = op.zero
                for s in range(a+1):
                    if s == height:
                        continue
                    w = Fraction(weight(max(s, height), min(s, height)))
                    if s < height:
                        w = -w
                    value = op.add(value, op.ratio(survival[s][a],
                                   w.numerator, w.denominator*2**(s+1)))
                b.append(value)
        rate = rates[height]
        combined = [op.add(op.mul(b[a], shifts[a]), op.ratio(means[a], 2, 1))
                    for a in range(size)]
        for a, alpha in enumerate(rates):
            for offset, beta in enumerate(rates[a:]):
                old = op.ratio(covariances[a][offset], 2*rate, rate+alpha+beta)
                noise = op.ratio(op.mul(combined[a], combined[a+offset]),
                                 rate*alpha*beta,
                                 (rate+alpha+beta)*(rate+alpha)*(rate+beta))
                covariances[a][offset] = op.add(old, noise)
        means = [op.ratio(combined[a], rate, rate+alpha)
                 for a, alpha in enumerate(rates)]
        if height < K and weight is None:
            for k in range(size):
                crossing = op.add(op.ratio(survival[height][k], 1, 2**(height+1)),
                                  op.ratio(survival[height+1][k], 1, 2**(height+2)))
                b[k] = op.add(b[k], op.neg(crossing))
    total = op.zero
    for row in covariances:
        for offset, value in enumerate(row):
            total = op.add(total, op.ratio(value, 1 if offset == 0 else 2, 1))
    return op.ratio(total, 1, 2**(K+1))


def path_error(K, L):
    """Rational upper bound; round sqrt(2^(K+1)) upward to a power of two."""
    d = 2**(K+1)
    epsilon = Fraction(4*(2**(K+2)-1)+1, 2**(L+1))
    root_d_upper = 2**((K+2)//2)
    return 8*root_d_upper*epsilon+d*epsilon**2


def certificate(K=48, L=176, bits=320):
    arithmetic = Dyadic(bits)
    lo, hi = recursive_variance(K, L, arithmetic)
    finite_lower, finite_upper = Fraction(lo, arithmetic.scale), Fraction(hi, arithmetic.scale)
    path = path_error(K, L)
    tail = tail_bound(K)
    return {'K': K, 'L': L, 'bits': bits,
            'finite_block_lower_exact': str(finite_lower),
            'finite_block_upper_exact': str(finite_upper),
            'arithmetic_width_exact': str(finite_upper-finite_lower),
            'path_truncation_bound_exact': str(path),
            'block_tail_bound_exact': str(tail),
            'lower_exact': str(finite_lower-path),
            'upper_exact': str(finite_upper+path+tail),
            'lower_decimal_outward': outward_decimal(finite_lower-path, 27),
            'upper_decimal_outward': outward_decimal(finite_upper+path+tail, 27, True),
            'rounding_and_truncation_certified': True}


def verify():
    from inversions.variance_limit import block_variance, direct_race_variance
    # Signed rounding matters: covariance coefficients need not be positive.
    op = Dyadic(12)
    for x in [Fraction(-5, 7), Fraction(0), Fraction(2, 9), Fraction(17, 3)]:
        ix = op.ratio(op.one, x.numerator, x.denominator)
        for y in [Fraction(-9, 5), Fraction(0), Fraction(7, 11)]:
            iy = op.ratio(op.one, y.numerator, y.denominator)
            for interval, exact in [(op.add(ix, iy), x+y), (op.mul(ix, iy), x*y)]:
                assert Fraction(interval[0], op.scale) <= exact <= Fraction(interval[1], op.scale)
    checks = []
    for K, L in [(0, 1), (0, 3), (1, 2), (1, 4), (2, 4), (3, 5)]:
        expected = block_variance(K, L, exact=True)
        assert recursive_variance(K, L, Rational()) == expected
        for bits in (40, 80):
            op = Dyadic(bits)
            lo, hi = recursive_variance(K, L, op)
            assert Fraction(lo, op.scale) <= expected <= Fraction(hi, op.scale)
        if (K, L) in [(0, 1), (1, 2)]:
            assert direct_race_variance(K, L) == expected
        checks.append({'K': K, 'L': L, 'exact_value': str(expected)})
    return checks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--K', type=int, default=48)
    parser.add_argument('--L', type=int, default=176)
    parser.add_argument('--bits', type=int, default=320)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    if args.bits < 1:
        parser.error('bits must be positive')
    checks = verify() if args.verify else []
    result = certificate(args.K, args.L, args.bits)
    result['independent_exact_checks'] = checks
    print(json.dumps(result, indent=2, allow_nan=False))
