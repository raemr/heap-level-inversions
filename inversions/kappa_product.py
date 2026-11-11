"""Certify the single q-product formula for the logarithmic mean coefficient."""
import argparse
import json
from fractions import Fraction as F
from math import prod
from inversions.mean_products import outward_decimal


def product_bounds(N=80):
    if N<1:raise ValueError('Require N>=1')
    q=F(1,2)
    ratio=prod(((1-q**(2*j+1))/(1-q**(2*j+2)) for j in range(N)),start=F(1))/3
    numerator_tail=q**(2*N+1)/(1-q*q)
    denominator_tail=q**(2*N+2)/(1-q*q)
    return ratio*(1-numerator_tail),ratio/(1-denominator_tail)


def euler_bounds(M=12,N=80):
    """Independent alternating-sum evaluation of the product numerator."""
    q=F(1,2);den=F(1);s=F(0)
    for k in range(M+1):
        if k:den*=1-q**(2*k)
        s+=(-1)**k*q**(k*k)/den
    nextterm=(-1)**(M+1)*q**((M+1)**2)/(den*(1-q**(2*(M+1))))
    low,high=sorted((s,s+nextterm))
    d=prod((1-q**(2*j+2) for j in range(N)),start=F(1))
    tail=q**(2*N+2)/(1-q*q)
    return low/(3*d),high/(3*d*(1-tail))


def verify():
    from inversions.logarithmic_mean import certificate
    old=certificate()
    reference=F(old['lower_exact']),F(old['upper_exact'])
    lower,upper=product_bounds()
    elo,ehi=euler_bounds()
    assert reference[0]<lower<upper<reference[1]
    assert max(lower,elo)<=min(upper,ehi)
    for N in range(1,15):
        lo,hi=product_bounds(N);nextlo,nexthi=product_bounds(N+1)
        assert lo<=nextlo<=nexthi<=hi
        assert lo<=lower<upper<=hi
    return {'contained_in_independent_density_certificate':True,
            'alternating_euler_enclosure_agrees':True,
            'nested_product_cutoffs':list(range(1,16))}


def report():
    lower,upper=product_bounds()
    return {'q':'1/2','terms':80,'formula':'(q;q^2)_infinity / (3*(q^2;q^2)_infinity)',
            'lower_exact':str(lower),'upper_exact':str(upper),
            'lower_decimal_outward':outward_decimal(lower,45),
            'upper_decimal_outward':outward_decimal(upper,45,True)}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--verify',action='store_true');args=p.parse_args()
    result={'certificate':report()}
    if args.verify:result['verification']=verify()
    print(json.dumps(result,indent=2))
