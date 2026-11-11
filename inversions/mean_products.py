"""Hypoexponential product formulas and certified fixed-point bounds for c."""
import argparse
import json
from decimal import Decimal, localcontext
from fractions import Fraction
from math import fsum, prod
from inversions.limit_constant import outer_tail_bound, path_tail_bound


def product_probability(r, s, K, exact=False):
    if not 0 <= s < r <= K:
        raise ValueError('Require 0 <= s < r <= K')
    cast = Fraction if exact else float
    rates = [2**(j+1)-1 for j in range(K+1)]
    terms = []
    for k in range(r, K+1):
        coefficient = cast(1)
        for j in range(r, K+1):
            if j != k:
                coefficient *= Fraction(rates[j], rates[j]-rates[k]) if exact else rates[j]/(rates[j]-rates[k])
        laplace = cast(1)
        for j in range(s, K+1):
            laplace *= Fraction(rates[j], rates[j]+rates[k]) if exact else rates[j]/(rates[j]+rates[k])
        terms.append(coefficient*laplace)
    return sum(terms, Fraction(0)) if exact else fsum(terms)


def infinite_coefficient(r, k):
    """Exact coefficient in the infinite survival expansion, q=1/2."""
    if not 0 <= r <= k:
        raise ValueError('Require 0 <= r <= k')
    t = k-r
    poch_r = prod(Fraction(2**j-1, 2**j) for j in range(1, r+1))
    poch_t = prod(Fraction(2**j-1, 2**j) for j in range(1, t+1))
    return Fraction((-1)**t, 2**(t*(t+1)//2))/(
        Fraction(2**(k+1)-1, 2**(k+1))*poch_r*poch_t)


def probability_interval(r, s, K, bits):
    """Certified dyadic enclosure of the finite phase race; exact integer ops."""
    scale = 1 << bits
    lower = [0]*(K-s+2)
    upper = lower.copy()
    for i in range(r, K+1):
        lo, hi = [scale], [scale]
        a = 2**(i+1)-1
        for j in range(s, K+1):
            b = 2**(j+1)-1
            denominator = a+b
            lo.append((a*lower[j-s+1]+b*lo[-1])//denominator)
            numerator = a*upper[j-s+1]+b*hi[-1]
            hi.append((numerator+denominator-1)//denominator)
        lower, upper = lo, hi
    return lower[-1], upper[-1]


def certified_constant(R=26, K=80, bits=160):
    if not 1 <= R <= K or bits < max(K, R+1):
        raise ValueError('Require 1 <= R <= K and bits >= max(K,R+1)')
    lower = upper = 0
    for r in range(1, R+1):
        for s in range(r):
            lo, hi = probability_interval(r, s, K, bits)
            divisor = 1 << (r+s+2)
            lower += lo//divisor
            upper += (hi+divisor-1)//divisor
    # Proven analytic bound from limiting-mean.md, represented exactly.
    analytic_error = outer_tail_bound(R)+path_tail_bound(R, K)
    numerator = analytic_error.numerator*(1 << bits)
    error = (numerator+analytic_error.denominator-1)//analytic_error.denominator
    return Fraction(lower-error, 1 << bits), Fraction(upper+error, 1 << bits)


def boxed_q_series(R=32, terms=24, product_terms=120):
    """Evaluate the infinite-coefficient boxed formula, with finite cutoffs.

    Independent high-precision numerical check; certification uses the positive
    race recurrence, not this alternating sum. Implements q-Pochhammer factors.
    """
    with localcontext() as context:
        context.prec = 70
        q = Decimal(1)/2
        def pochhammer(a):
            value = Decimal(1)
            for _ in range(product_terms):
                value *= 1-a
                a *= q
            return value
        laplace = {}
        total = Decimal(0)
        for r in range(1, R+1):
            for s in range(r):
                probability = Decimal(0)
                for k in range(r, r+terms):
                    if (s, k) not in laplace:
                        laplace[s, k] = pochhammer(q**(s+1))/pochhammer(
                            (2-q**(-k-1))*q**(s+1))
                    coefficient = infinite_coefficient(r, k)
                    probability += (Decimal(coefficient.numerator)
                                    /Decimal(coefficient.denominator)*laplace[s, k])
                total += q**(r+s)*probability/4
        return +total


def outward_decimal(value, digits, upward=False):
    scale = 10**digits
    units, rem = divmod(value.numerator*scale, value.denominator)
    units += bool(upward and rem)
    sign = '-' if units < 0 else ''
    whole, fraction = divmod(abs(units), scale)
    return f'{sign}{whole}.{fraction:0{digits}d}'


def verify():
    from inversions.limit_constant import probability
    for K in range(1, 9):
        for r in range(1, K+1):
            for s in range(r):
                exact = probability(r, s, K, True)
                assert product_probability(r, s, K, True) == exact
                lo, hi = probability_interval(r, s, K, 24)
                assert Fraction(lo, 2**24) <= exact <= Fraction(hi, 2**24)
    assert infinite_coefficient(1, 1) == Fraction(8, 3)
    lo, hi = certified_constant(4, 8, 32)
    from inversions.limit_constant import constant
    mid, err = constant(4, 8, True)
    assert lo <= mid-err and hi >= mid+err
    # End-to-end coverage of the boxed infinite q-series, not just ingredients.
    q_value = boxed_q_series()
    refined = boxed_q_series(36, 26, 128)
    assert abs(q_value-refined) < Decimal('1e-18')
    lo, hi = certified_constant()
    assert lo < Fraction(q_value) < hi
    assert lo < Fraction(refined) < hi
    return str(refined)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify', action='store_true')
    p.add_argument('--R', type=int, default=26)
    p.add_argument('--K', type=int, default=80)
    p.add_argument('--bits', type=int, default=160)
    args = p.parse_args()
    q_value = verify() if args.verify else None
    lo, hi = certified_constant(args.R, args.K, args.bits)
    print(json.dumps({'R': args.R, 'K': args.K, 'bits': args.bits,
                      'verification_passed': args.verify,
                      'boxed_q_series_numerical_check': q_value,
                      'lower_exact': str(lo), 'upper_exact': str(hi),
                      'lower_decimal_outward': outward_decimal(lo, 18),
                      'upper_decimal_outward': outward_decimal(hi, 18, True),
                      'rounding_and_truncation_certified': True}, indent=2))
