"""Height-polynomial mixed covariance via shared-prefix two-path races.

Compute Cov(I_h, W_h,L) without enumerating tree vertices or inversion pairs.
All arithmetic supports exact fractions or outward-rounded dyadic intervals.
"""
import argparse
import json
from fractions import Fraction as F
from inversions.variance_certificate import Dyadic, Rational, recursive_variance, path_error
from inversions.variance_residual import coefficients, interval_dict


def ordering_matrix(ell, last_shared, tilt, op):
    """P(unmarked endpoint b precedes marked endpoint a), all a,b<ell.

    Both serial paths start at height ell-1. Marked rates get +tilt at
    heights >=last_shared. Flux across completion of b is accumulated over
    states where marked endpoint a has not completed.
    """
    reach=[[op.zero]*ell for _ in range(ell)]
    flux=[[op.zero]*ell for _ in range(ell)]
    reach[ell-1][ell-1]=op.one
    for i in range(ell-1,-1,-1):
        marked=2**(i+1)-1+(tilt if i>=last_shared else 0)
        for j in range(ell-1,-1,-1):
            other=2**(j+1)-1
            p=reach[i][j]
            down=op.ratio(p,marked,marked+other)
            across=op.ratio(p,other,marked+other)
            flux[i][j]=across
            if i: reach[i-1][j]=op.add(reach[i-1][j],down)
            if j: reach[i][j-1]=op.add(reach[i][j-1],across)
    result=[[op.zero]*ell for _ in range(ell)]
    for b in range(ell):
        total=op.zero
        for a in range(ell-1,-1,-1):
            total=op.add(total,flux[a][b])
            result[a][b]=total
    return result


def tilted_mean_changes(h,tilt,op,baseline):
    """E_tilt I-E I for a canonical marked vertex at every height r."""
    changes=[op.zero]*(h+1)
    for ell in range(1,h+1):
        divergence=[]
        terminal=[]
        for j in range(ell):
            matrix=ordering_matrix(ell,j,tilt,op)
            a_total=b_total=op.zero
            for m in range(j+1):
                row=op.zero
                for o in range(ell):
                    if m==o: continue
                    delta=op.add(matrix[m][o],op.neg(baseline[ell][m][o]))
                    # If marked is deeper, the desired inversion is the
                    # complement of this event, hence the negative sign.
                    count=(1 if m>o else -1)*2**(ell-1-o)
                    row=op.add(row,op.ratio(delta,count,1))
                mult=1 if m==j else 2**(j-m-1)
                a_total=op.add(a_total,op.ratio(row,mult,1))
                b_total=op.add(b_total,op.ratio(row,2**(j-m),1))
            divergence.append(a_total)
            terminal.append(b_total)
        later=op.zero
        for r in range(ell-1,-1,-1):
            changes[r]=op.add(changes[r],op.add(terminal[r],later))
            later=op.add(later,divergence[r])
    return changes


def fast_projection_covariance(h,L,op):
    rates,rows=coefficients(h,L,op)
    baseline={ell:ordering_matrix(ell,0,0,op) for ell in range(1,h+1)}
    total=op.zero
    for k,rate in enumerate(rates):
        changes=tilted_mean_changes(h,rate,op,baseline)
        laplace=op.one
        for r in range(h,-1,-1):
            laplace=op.ratio(laplace,rates[r],rates[r]+rate)
            term=op.mul(op.mul(rows[r][k],changes[r]),laplace)
            total=op.add(total,op.ratio(term,2**(h-r),1))
    return total


def verify():
    from inversions.variance_residual import race,projection_covariance,tilted_pair_types
    op=Rational()
    matrix_checks=0
    for ell in range(1,6):
        for j in range(ell):
            for tilt in (0,1,7):
                matrix=ordering_matrix(ell,j,tilt,op)
                for a in range(ell):
                    for b in range(ell):
                        marked=tuple((k,int(k>=j)) for k in range(ell-1,a-1,-1))
                        other=tuple((k,0) for k in range(ell-1,b-1,-1))
                        assert matrix[a][b]==race(marked,other,tilt,op)
                        matrix_checks+=1
    checks=[]
    for h in range(1,6):
        baseline={ell:ordering_matrix(ell,0,0,op) for ell in range(1,h+1)}
        for tilt in (1,7):
            actual=tilted_mean_changes(h,tilt,op,baseline)
            for r in range(h+1):
                expected=sum((count*(race(*pair,tilt,op)-race(*pair,0,op))
                              for pair,count in tilted_pair_types(h,r).items()),F(0))
                assert actual[r]==expected,(h,r,tilt)
        L=h+2
        actual=fast_projection_covariance(h,L,op)
        expected=projection_covariance(h,L,op)
        assert actual==expected,(h,L)
        interval_op=Dyadic(96)
        lo,hi=fast_projection_covariance(h,L,interval_op)
        assert F(lo,interval_op.scale)<=actual<=F(hi,interval_op.scale)
        checks.append({'h':h,'L':L,'covariance_exact':str(actual)})
    return {'matrix_vs_serial_race_checks':matrix_checks,
            'marked_pair_enumeration_heights':list(range(1,6)),
            'full_covariance_checks':checks}


def report(h,L=112,bits=256):
    op=Dyadic(bits);n=2**(h+1)-1;d=n+1
    lo,hi=fast_projection_covariance(h,L,op)
    epsilon=F(4*(2**(h+2)-1)+1,2**(L+1))
    error=4*n*n*2**((h+2)//2)*epsilon
    covlo,covhi=F(lo,op.scale)-error,F(hi,op.scale)+error
    vl,vh=recursive_variance(h,L,op)
    vl,vh=F(vl,op.scale)-path_error(h,L),F(vh,op.scale)+path_error(h,L)
    alo,ahi=covlo/d-d*vh,covhi/d-d*vl
    # Number of reached states per tilted frequency: sum ell^3.
    return {'h':h,'n':n,'L':L,'bits':bits,
            'two_path_states_per_frequency':(h*(h+1)//2)**2,
            'covariance_I_W':interval_dict(covlo,covhi),
            'a_h':interval_dict(alo,ahi)}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify',action='store_true')
    p.add_argument('--heights',nargs='*',type=int,default=[])
    p.add_argument('--extended',action='store_true',help='Reproduce the committed mixed-term schedule through height 32')
    p.add_argument('--cutoff',type=int,default=112)
    p.add_argument('--bits',type=int,default=256)
    args=p.parse_args()
    if args.extended and args.heights:p.error('Use --extended or --heights, not both')
    if args.bits<1:p.error('Require positive bits')
    if any(not 1<=h<args.cutoff for h in args.heights):p.error('Require 1<=h<cutoff')
    result={'status':'certified finite-height mixed term; convergence unproved'}
    if args.verify:result['verification']=verify()
    schedule=([(h,112,256) for h in (8,10,12,14,16,18,20)]
              +[(h,160,320) for h in (24,28,32)] if args.extended
              else [(h,args.cutoff,args.bits) for h in args.heights])
    result['rows']=[report(h,L,bits) for h,L,bits in schedule]
    print(json.dumps(result,indent=2))
