"""Positive one-index reduction of the mean coefficients; standard library only.

See notes/compact-mean.md. Run --verify to compare exact rational identities
against the original path-race formula and independently computed finite means.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import prod

from repair.repair_certificate import FixedIntervals, decimal_outward

q = F(1, 2)


@lru_cache(None)
def Q(n):
    assert n >= 0
    return prod((1 - q**j for j in range(1, n + 1)), start=F(1))


def finite_term(k, K):
    """Positive kth summand in c_(K,K), 1 <= k <= K."""
    assert 1 <= k <= K
    b = 2**k - 1
    numerator = q**(k + 2 + k*(k-1)//2) * Q(K+1)**2
    numerator *= prod((b + q**j for j in range(1, k)), start=F(1))
    denominator = Q(k+1)*Q(k-1)*Q(K-k)
    denominator *= prod((1 + b*q**j for j in range(K+1)), start=F(1))
    return numerator / denominator


def finite_c(K):
    return sum((finite_term(k, K) for k in range(1, K+1)), F(0))


def inversion_mean(h):
    return 2**(h+2) * sum((2**K * finite_c(K) for K in range(h)), F(0))


def divide(iv, x, y):
    assert 0 <= x[0] <= x[1] and 0 < y[0] <= y[1]
    return x[0]*iv.scale//y[1], -((-x[1]*iv.scale)//y[0])


def infinite_terms(terms=80, product_cutoff=256, bits=512):
    """Fixed-point rational enclosures, using only positive products."""
    assert 1 <= terms < product_cutoff < bits
    iv = FixedIntervals(bits)
    one = (iv.scale, iv.scale)
    Qs = [one]
    for j in range(1, product_cutoff+1):
        Qs.append(iv.multiply(Qs[-1], iv.fraction(1-q**j)))
    Qinf = (iv.multiply(Qs[-1], iv.fraction(1-q**product_cutoff))[0], Qs[-1][1])
    result = []
    for k in range(1, terms+1):
        x = q**k
        A = one
        B = one
        C = one
        for j in range(1, k):
            A = iv.multiply(A, iv.fraction(1 + q**(k+j)/(1-x)))
        for j in range(1, k+1):
            B = iv.multiply(B, iv.fraction(1 + q**j/(1-x)))
        for j in range(product_cutoff):
            C = iv.multiply(C, iv.fraction(1+(1-x)*q**j))
        # For the omitted positive factors, product(1+u) <= 1/(1-sum(u)).
        tail = 2*(1-x)*q**product_cutoff
        C = (C[0], divide(iv, C, iv.fraction(1-tail))[1])
        numerator = iv.multiply(iv.fraction(q**(2*k+2)/(1-x)), iv.multiply(Qinf, A))
        denominator = iv.multiply(iv.multiply(Qs[k+1], Qs[k-1]), iv.multiply(B, C))
        result.append(divide(iv, numerator, denominator))
    return result, iv.scale


def certificate(terms=80, product_cutoff=256, bits=512):
    values, scale = infinite_terms(terms, product_cutoff, bits)
    lower = F(sum(v[0] for v in values), scale)
    tail = F(16, 27)*q**(2*terms)
    upper = F(sum(v[1] for v in values), scale)+tail
    return {'terms': terms, 'product_cutoff': product_cutoff, 'fixed_point_bits': bits,
            'lower_exact': str(lower), 'upper_exact': str(upper),
            'lower_decimal': decimal_outward(lower, 45),
            'upper_decimal': decimal_outward(upper, 45, True),
            'series_tail_bound_exact': str(tail),
            'first_terms_intervals': [[str(F(a, scale)), str(F(b, scale))] for a,b in values[:6]]}


def verify():
    from repair.closed_forms import finite_race_product, survival_coefficients
    from inversions.heap_level_inversions import perfect_mean_by_pairs
    identity_checks = 0
    for K in range(1, 13):
        rates = [(1 << (j+1))-1 for j in range(K+1)]
        coefficients = [survival_coefficients(tuple(rates[r:])) for r in range(K+1)]
        for k in range(1, K+1):
            # Direct grouping of the original three-index sum, not the
            # q-binomial reduction used by finite_term.
            direct = F(0)
            for r in range(1, k+1):
                for s in range(r):
                    laplace = prod((F(rate, rate+rates[k]) for rate in rates[s:]), start=F(1))
                    direct += q**(r+s+2)*coefficients[r][k-r]*laplace
            assert direct == finite_term(k, K) > 0
            identity_checks += 1
        original = sum((q**(r+s+2)*finite_race_product(r,s,K)
                        for r in range(1,K+1) for s in range(r)), F(0))
        assert finite_c(K) == original
    for h in range(11):
        assert inversion_mean(h) == perfect_mean_by_pairs(h, exact=True)
    # Validate the interval quotient against exact rational division.
    iv = FixedIntervals(128)
    for a in (F(0), F(1,3), F(7,2)):
        for b in (F(1,7), F(2), F(9,5)):
            lo, hi = divide(iv, iv.fraction(a), iv.fraction(b))
            assert F(lo,iv.scale) <= a/b <= F(hi,iv.scale)
    a = certificate(48,160,320)
    b = certificate(64,208,416)
    assert max(F(a['lower_exact']),F(b['lower_exact'])) <= min(F(a['upper_exact']),F(b['upper_exact']))
    # Each finite spectral term increases with cutoff, as proved in the note.
    for k in range(1,9):
        assert all(finite_term(k,K) < finite_term(k,K+1) for K in range(k,k+6))
    return {'exact_grouped_spectral_identity_checks': identity_checks,
            'exact_original_race_sums_through_K': 12,
            'independent_exact_mean_heights': list(range(11)),
            'positive_interval_division_checks': 9,
            'monotonicity_checks': 48,
            'independent_certificate_settings': [[48,160,320],[64,208,416]]}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    checks = verify() if args.verify else None
    print(json.dumps({'checks': checks, 'c_certificate': certificate(),
                      'finite_means': [{'h': h, 'n':2**(h+1)-1, 'exact':str(inversion_mean(h))}
                                       for h in range(9)]}, indent=2))
