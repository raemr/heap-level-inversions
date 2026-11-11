"""Certified finite-height covariance with the block projection, not a gamma proof."""
import argparse
import json
from collections import Counter
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from inversions.covariance_races import eligible_pairs
from inversions.variance_certificate import Dyadic, recursive_variance, path_error
from inversions.mean_products import outward_decimal


def coefficients(h, L, op):
    rates = [2**(j+1)-1 for j in range(L+1)]
    survival = [[op.zero]*(L+1) for _ in rates]
    for k, rate in enumerate(rates):
        value = op.one
        for j in range(k+1, L+1):
            value = op.ratio(value, rates[j], rates[j]-rate)
        survival[k][k] = value
        for s in range(k-1, -1, -1):
            value = op.ratio(value, rates[s], rates[s]-rate)
            survival[s][k] = value
    rows = []
    for r in range(h+1):
        row = []
        for a, rate in enumerate(rates):
            value = op.zero
            for s in range(a+1):
                if s != r:
                    value = op.add(value, op.ratio(survival[s][a],
                                   1 if s > r else -1, 2**(s+1)))
            for j in range(h+1, L+1):
                value = op.ratio(value, rates[j], rates[j]+rate)
            row.append(value)
        rows.append(row)
    return rates, rows


def tilted_pair_types(h, r):
    """Aggregate actual eligible pairs relative to one canonical height-r vertex."""
    n = 2**(h+1)-1
    z = 2**(h-r)  # one-based, on the leftmost root path
    ancestors = set()
    while z:
        ancestors.add(z)
        z //= 2
    result = Counter()
    for u0, v0 in eligible_pairs(n):
        u, v = u0+1, v0+1
        pu, pv = [], []
        while u != v:
            if u.bit_length() >= v.bit_length():
                pu.append((h-u.bit_length()+1, int(u in ancestors)))
                u //= 2
            else:
                pv.append((h-v.bit_length()+1, int(v in ancestors)))
                v //= 2
        if any(flag for _, flag in pu+pv):
            result[tuple(reversed(pu)), tuple(reversed(pv))] += 1
    return result


def race(u, v, a, op):
    """Probability v's serial path finishes first; independent exponential races."""
    ru = [2**(r+1)-1+flag*a for r, flag in u]
    rv = [2**(r+1)-1+flag*a for r, flag in v]
    table = [[op.zero]*(len(v)+1) for _ in range(len(u)+1)]
    for i in range(len(u)):
        table[i][-1] = op.one
    for i in range(len(u)-1, -1, -1):
        for j in range(len(v)-1, -1, -1):
            total = ru[i]+rv[j]
            table[i][j] = op.add(op.ratio(table[i+1][j], ru[i], total),
                                 op.ratio(table[i][j+1], rv[j], total))
    return table[0][0]


def projection_covariance(h, L, op):
    """Cov(I_h,W_h,L), via exponential tilting; no four-path variance calculation."""
    rates, rows = coefficients(h, L, op)
    total = op.zero
    for r in range(h+1):
        types = tilted_pair_types(h, r)
        baselines = {pair: race(*pair, 0, op) for pair in types}
        for a, rate in enumerate(rates):
            delta = op.zero
            for pair, count in types.items():
                difference = op.add(race(*pair, rate, op), op.neg(baselines[pair]))
                delta = op.add(delta, op.ratio(difference, count, 1))
            term = op.mul(rows[r][a], delta)
            for j in range(r, h+1):
                term = op.ratio(term, rates[j], rates[j]+rate)
            total = op.add(total, op.ratio(term, 2**(h-r), 1))
    return total


def exact_variances():
    root = Path(__file__).parent/'results'
    rows = json.loads((root/'concentration.json').read_text())['exact_variances']
    rows += json.loads((root/'finite-variance-orbits.json').read_text())['results']
    return {row['n']: F(row['variance']) for row in rows}


def interval_dict(lo, hi):
    return {'lower_exact': str(lo), 'upper_exact': str(hi),
            'lower_decimal_outward': outward_decimal(lo, 16),
            'upper_decimal_outward': outward_decimal(hi, 16, True)}


def report(heights=(2,3,4,5,6), L=80, bits=224):
    variances = exact_variances()
    op = Dyadic(bits)
    rows = []
    for h in heights:
        d, n = 2**(h+1), 2**(h+1)-1
        vlow, vhigh = recursive_variance(h, L, op)
        vlow, vhigh = F(vlow, op.scale)-path_error(h,L), F(vhigh, op.scale)+path_error(h,L)
        clow, chigh = projection_covariance(h, L, op)
        epsilon = F(4*(2**(h+2)-1)+1, 2**(L+1))
        # sqrt(Var I)<=4*n^(3/2); ||center(W-W_L)||_2<=n*epsilon.
        cov_error = 4*n*n*2**((h+2)//2)*epsilon
        clow, chigh = F(clow,op.scale)-cov_error, F(chigh,op.scale)+cov_error
        # a_h=Cov(W,R)/d, b_h=Var(R)/d^2; R=I-dW+constant.
        alo, ahi = clow/d-d*vhigh, chigh/d-d*vlow
        blo = variances[n]/d**2+d*vlow-2*chigh/d
        bhi = variances[n]/d**2+d*vhigh-2*clow/d
        rho_lo = variances[n]/d**2-d*vhigh
        rho_hi = variances[n]/d**2-d*vlow
        rows.append({'h':h,'n':n,'v_h':interval_dict(vlow,vhigh),
                     'covariance_I_W':interval_dict(clow,chigh),
                     'a_h':interval_dict(alo,ahi),'b_h':interval_dict(blo,bhi),
                     'rho_h':interval_dict(rho_lo,rho_hi)})
    return {'L':L,'bits':bits,'status':'certified finite-height values; limits unproved',
            'rows':rows}


def verify():
    from inversions.variance_certificate import Rational
    from math import prod
    op = Rational()
    # Independently integrate over every linear-extension ordering of all clocks.
    # Exponential tilting on a path is checked against the exact frontier race.
    h,L=2,3
    rates, rows = coefficients(h,L,op)
    n=7
    pairs=eligible_pairs(n)
    def total_race(a,z):
        path=set()
        while True:
            path.add(z)
            if z==0: break
            z=(z-1)//2
        fullrates=[2**(h-((i+1).bit_length()-1)+1)-1+(a if i in path else 0) for i in range(n)]
        @cache
        def visit(mask):
            if mask==(1<<n)-1: return F(0)
            frontier=[i for i in range(n) if not mask>>i&1 and (i==0 or mask>>((i-1)//2)&1)]
            denominator=sum(fullrates[i] for i in frontier)
            answer=F(0)
            for i in frontier:
                increment=sum(1 for u,v in pairs if u==i and mask>>v&1)
                answer+=F(fullrates[i],denominator)*(increment+visit(mask|(1<<i)))
            return answer
        return visit(0)
    baseline=total_race(0,0)
    expected=F(0)
    for z in range(n):
        r=h-((z+1).bit_length()-1)
        for a,rate in enumerate(rates):
            lt=prod(F(rates[j],rates[j]+rate) for j in range(r,h+1))
            expected+=rows[r][a]*lt*(total_race(rate,z)-baseline)
    actual=projection_covariance(h,L,op)
    assert actual==expected
    interval_op=Dyadic(64)
    lo,hi=projection_covariance(h,L,interval_op)
    assert F(lo,interval_op.scale)<=actual<=F(hi,interval_op.scale)
    assert projection_covariance(1,3,op)==0
    assert actual>0
    return {'height':h,'cutoff':L,'covariance_exact':str(actual)}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    parser.add_argument('--heights',type=int,nargs='+',default=[2,3,4,5,6])
    parser.add_argument('--cutoff',type=int,default=80)
    args=parser.parse_args()
    result=report(args.heights,args.cutoff)
    if args.verify: result['independent_check']=verify()
    print(json.dumps(result,indent=2))
