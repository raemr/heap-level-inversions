"""Certified linear correction to the perfect-tree mean."""
import argparse
import json
from fractions import Fraction

from inversions.mean_products import certified_constant, outward_decimal, probability_interval


def finite_diagonal_interval(K, bits):
    """Dyadic enclosure of c_K,K; c_0,0 is defined as zero."""
    lower = upper = 0
    for r in range(1, K+1):
        for s in range(r):
            lo, hi = probability_interval(r, s, K, bits)
            denominator = 2**(r+s+2)
            lower += lo//denominator
            upper += (hi+denominator-1)//denominator
    return lower, upper


def beta_tail(J):
    return Fraction(9*J*J+57*J+112, 27*2**J)


def linear_correction(J=40, bits=192):
    # Choose enough mean precision that multiplication by 2^J is harmless.
    R, K = J+8, J+24
    c_lo, c_hi = certified_constant(R, K, bits)
    scale = 2**bits
    lower = upper = Fraction(0)
    for height in range(J+1):
        lo, hi = finite_diagonal_interval(height, bits)
        lower += 2**(height+1)*(c_lo-Fraction(hi, scale))
        upper += 2**(height+1)*(c_hi-Fraction(lo, scale))
    tail = beta_tail(J)
    lower -= tail
    upper += tail
    return {'J': J, 'bits': bits, 'mean_R': R, 'mean_K': K,
            'tail_bound_exact': str(tail),
            'lower_exact': str(lower), 'upper_exact': str(upper),
            'lower_decimal_outward': outward_decimal(lower, 18),
            'upper_decimal_outward': outward_decimal(upper, 18, True),
            'rounding_and_truncation_certified': True}


def verify():
    from inversions.heap_level_inversions import perfect_mean_by_pairs
    from inversions.limit_constant import constant, probability
    diagonals = [Fraction(0)]+[constant(k, k, exact=True)[0] for k in range(1, 8)]
    for h in range(1, 9):
        reconstructed = 2**(h+2)*sum(2**k*diagonals[k] for k in range(h))
        assert reconstructed == perfect_mean_by_pairs(h)
    # The second-order probability bound dominates the exact difference between
    # two finite cutoffs too, with Var(tail) summed only over added phases.
    for K in range(1, 6):
        L = K+3
        tail_variance = sum((Fraction(1, (2**(j+1)-1)**2)
                             for j in range(K+1, L+1)), Fraction(0))
        for r in range(1, K+1):
            for s in range(r):
                difference = abs(probability(r, s, L, True)-probability(r, s, K, True))
                assert difference <= (2**(r+1)-1)*(2**(s+1)-1)*tail_variance
    for k in range(1, 6):
        lo, hi = finite_diagonal_interval(k, 40)
        assert Fraction(lo, 2**40) <= diagonals[k] <= Fraction(hi, 2**40)
    return {'finite_mean_identity_heights': list(range(1, 9)),
            'second_order_exact_probability_checks': True,
            'directed_interval_checks': True}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--J', type=int, default=40)
    parser.add_argument('--bits', type=int, default=192)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    if args.J < 0 or args.bits < args.J+24:
        parser.error('Require J >= 0 and bits >= J+24')
    checks = verify() if args.verify else None
    result = linear_correction(args.J, args.bits)
    result['verification'] = checks
    print(json.dumps(result, indent=2, allow_nan=False))
