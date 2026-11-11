"""Evaluate the limiting mean constant; see notes/limiting-mean.md.

The analytic truncation error is rigorous; Python floating-point rounding
is NOT included in that bound. The printed interval is not a certified
interval-arithmetic enclosure.
"""
import argparse
import json
from fractions import Fraction


def probability(r, s, K, exact=False):
    """P(sum_{k=s}^K Exp(lambda_k) < sum_{k=r}^K Exp(lambda_k)).
    The two sums are independent, and lambda_k=2**(k+1)-1.
    Compare paths in descending k by exponential races.
    """
    cast = Fraction if exact else float
    # g(i,j): probability V finishes first with remaining phases i..r, j..s.
    # U already finished => zero; V already finished => one.
    previous = [cast(0)]*(K-s+2)
    for i in range(r, K+1):
        row = [cast(1)]
        a = 2**(i+1)-1
        for j in range(s, K+1):
            b = 2**(j+1)-1
            pu = Fraction(a,a+b) if exact else a/(a+b)
            pv = Fraction(b,a+b) if exact else b/(a+b)
            row.append(pu*previous[j-s+1]+pv*row[-1])
        previous = row
    return previous[-1]


def outer_tail_bound(R):
    """Bound the omitted r>R rows using P(S_s'<S_r) <= lambda_s E[S_r]."""
    return Fraction(3*R+4, 18*4**R)/(1-Fraction(1, 2**(R+2)))


def path_tail_bound(R, K):
    """Centered independent omitted tails give a second-order error."""
    return min(Fraction(2, 2**K), Fraction(R*(R+1), 6*4**K))


def constant(R=24, K=48, exact=False):
    if not 1 <= R <= K:
        raise ValueError('Require 1 <= R <= K')
    total = Fraction(0) if exact else 0.0
    for r in range(1,R+1):
        for s in range(r):
            weight=Fraction(1,2**(r+s+2)) if exact else 2.0**(-r-s-2)
            total += weight*probability(r,s,K,exact)
    bound=outer_tail_bound(R)+path_tail_bound(R, K)
    return total,bound


def verify():
    from inversions.heap_level_inversions import perfect_mean_by_pairs
    # Independently sum finite-tree pair types, using the phase recurrence above.
    for h in range(2,7):
        total=Fraction(0)
        for a in range(h):
            for d in range(a+1,h):
                for e in range(d+1,h+1):
                    total+=2**(d+e-a-1)*probability(h-d,h-e,h-a-1,True)
        assert total==perfect_mean_by_pairs(h),h
    for r in range(1,5):
        for s in range(r):
            assert abs(probability(r,s,8)-float(probability(r,s,8,True)))<1e-12


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--R',type=int,default=24)
    p.add_argument('--K',type=int,default=48)
    p.add_argument('--exact',action='store_true')
    p.add_argument('--verify',action='store_true')
    args=p.parse_args()
    if args.verify:verify()
    value,error=constant(args.R,args.K,args.exact)
    print(json.dumps({'R':args.R,'K':args.K,'estimate':float(value),
                      'analytic_truncation_bound':float(error),
                      'exact_value':str(value) if args.exact else None,
                      'rounding_certified':args.exact},indent=2))
