"""Certify the logarithmic mean coefficient and test finite-height differences."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from inversions.variance_certificate import Dyadic, Rational
from inversions.mean_products import outward_decimal


def density_coefficients(N, op):
    rates = [2**j for j in range(N+1)]
    coefficients = []
    for k, rate in enumerate(rates):
        value = op.ratio(op.one, rate, 1)
        for j, other in enumerate(rates):
            if j != k:
                value = op.ratio(value, other, other-rate)
        coefficients.append(value)
    return rates, coefficients


def density_square_integral(N, op):
    rates, coefficients = density_coefficients(N, op)
    value = op.zero
    for j, a in enumerate(rates):
        for k in range(j,N+1):
            term = op.mul(coefficients[j],coefficients[k])
            value = op.add(value,op.ratio(term,1 if j==k else 2,a+rates[k]))
    return value


def certificate(N=80,bits=256):
    if N<1: raise ValueError('Require N>=1')
    op=Dyadic(bits)
    lo,hi=density_square_integral(N,op)
    # rho_N is globally 2-Lipschitz; E omitted tail=2^-N.
    # |integral rho^2-integral rho_N^2|<=4*2^-N.
    error=F(8,3*2**N)
    lower=F(2*lo,3*op.scale)-error
    upper=F(2*hi,3*op.scale)+error
    return {'N':N,'bits':bits,'path_error_exact':str(error),
            'lower_exact':str(lower),'upper_exact':str(upper),
            'lower_decimal_outward':outward_decimal(lower,22),
            'upper_decimal_outward':outward_decimal(upper,22,True)}


def verify():
    op=Rational()
    for N in range(1,7):
        rates,coeff=density_coefficients(N,op)
        assert sum(c/a for c,a in zip(coeff,rates))==1
        assert sum(coeff)==0
        # A second expression is E[rho_N(Y_N)], using the Laplace product.
        independent=F(0)
        for c,a in zip(coeff,rates):
            laplace=F(1)
            for b in rates: laplace*=F(b,b+a)
            independent+=c*laplace
        actual=density_square_integral(N,op)
        assert actual==independent
        interval_op=Dyadic(80)
        lo,hi=density_square_integral(N,interval_op)
        assert F(lo,interval_op.scale)<=actual<=F(hi,interval_op.scale)
    assert density_square_integral(1,op)==F(1,3)
    return {'exact_product_vs_integrated_square_cutoffs':list(range(1,7)),
            'outward_arithmetic_checks':True}


def finite_evidence(max_height=14):
    from inversions.heap_level_inversions import perfect_mean_by_pairs
    root=Path(__file__).parent/'results'
    c=json.loads((root/'mean-certified.json').read_text())
    beta=json.loads((root/'mean-correction.json').read_text())
    # Existing result formats expose exact rational endpoints.
    clo,chi=F(c['lower_exact']),F(c['upper_exact'])
    blo,bhi=F(beta['lower_exact']),F(beta['upper_exact'])
    rows=[]
    for h in range(2,max_height+1):
        n=2**(h+1)-1
        mean=perfect_mean_by_pairs(h)
        lo,hi=mean-chi*n*n+blo*n,mean-clo*n*n+bhi*n
        row={'h':h,'n':n,'mean_exact':str(mean),
             'mean_after_quadratic_and_linear_lower':str(lo),
             'mean_after_quadratic_and_linear_upper':str(hi)}
        if rows:
            previous=rows[-1]
            oldn=previous['n']
            delta=mean-F(previous['mean_exact'])
            # Share the same c,beta in the two means; do not subtract intervals independently.
            dlo=delta-chi*(n*n-oldn*oldn)+blo*(n-oldn)
            dhi=delta-clo*(n*n-oldn*oldn)+bhi*(n-oldn)
            row['successive_increment_lower']=float(dlo)
            row['successive_increment_upper']=float(dhi)
        rows.append(row)
        if len(rows)>=4:
            means=[F(x['mean_exact']) for x in rows[-4:]]
            estimate=(-8*means[0]+14*means[1]-7*means[2]+means[3])/3
            row['annihilator_kappa_estimate_exact']=str(estimate)
            row['annihilator_kappa_estimate']=float(estimate)
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify',action='store_true')
    p.add_argument('--finite',action='store_true')
    args=p.parse_args()
    result={'certificate':certificate()}
    if args.verify: result['verification']=verify()
    if args.finite: result['finite_evidence']=finite_evidence()
    print(json.dumps(result,indent=2))
