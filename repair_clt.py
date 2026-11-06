"""Exact finite diagnostics for notes/repair-clt.md, standard library only.

The asymptotic theorem is proved in the note, not by these finite checks.
No files are written. Run: python3 repair_clt.py --verify
"""
import argparse
from fractions import Fraction as Q
from itertools import permutations
import json
from math import factorial


def exact_tail_moments(h):
    """Count all heap labelings by frontier profiles and additive moments.

    Transition multiplicity is the number of available vertices, not a
    simulation transition probability. At full size every labeling has weight
    one. Components K=0,...,h-1 count movers whose original height exceeds K.
    """
    n, q = 2**(h+1)-1, h+1
    zero = (0,)*q
    states = {zero: [1]+[0]*(2*h)}
    peak = 1
    for label in range(1, n+1):
        nxt = {}
        for profile, values in states.items():
            mass = values[0]
            for depth in range(q):
                available = ((1-profile[0]) if depth == 0 else
                             2*profile[depth-1]-profile[depth])
                if not available:
                    continue
                target = list(profile)
                target[depth] += 1
                target = tuple(target)
                dest = nxt.setdefault(target, [0]*(1+2*h))
                dest[0] += available*mass
                height = h-depth
                down = label > 2**(depth+1)-1
                for k in range(h):
                    reward = int(down and height > k)
                    first, second = values[1+k], values[1+h+k]
                    dest[1+k] += available*(first+reward*mass)
                    dest[1+h+k] += available*(second+2*reward*first+reward*mass)
        states = nxt
        peak = max(peak, len(states))
    assert len(states) == 1
    values = next(iter(states.values()))
    hook = 1
    for height in range(q):
        hook *= (2**(height+1)-1)**(2**(h-height))
    assert values[0]*hook == factorial(n)
    rows = []
    for k in range(h):
        mean = Q(values[1+k], values[0])
        second = Q(values[1+h+k], values[0])
        variance = second-mean*mean
        L = h-k
        exact_bound = 4*(6*2**L-L*L-4*L-6)
        assert 0 <= variance <= exact_bound <= 24*2**L
        rows.append({'K': k, 'mean': str(mean), 'variance': str(variance),
                     'variance_over_n': str(variance/n),
                     'proved_variance_upper_bound': exact_bound})
    return {'height': h, 'n': n, 'heap_count': values[0],
            'peak_profiles': peak, 'tails': rows}


def direct_seven():
    count, first, second = 0, [0, 0], [0, 0]
    for a in permutations(range(1, 8)):
        if not all(a[(i-1)//2] < a[i] for i in range(1, 7)):
            continue
        count += 1
        for k in range(2):
            d = sum(2-((i+1).bit_length()-1) > k and
                    x > 2**((i+1).bit_length())-1 for i, x in enumerate(a))
            first[k] += d
            second[k] += d*d
    result = exact_tail_moments(2)
    assert count == result['heap_count']
    for k in range(2):
        mean = Q(first[k], count)
        var = Q(second[k], count)-mean*mean
        assert str(mean) == result['tails'][k]['mean']
        assert str(var) == result['tails'][k]['variance']
    return count


def a1_certificate(cutoff=12):
    """At q1=log 2 the finite density is exactly rational.

    Its infinite-path density error is <=2*lambda1*lambda2*2^-cutoff.
    Since p1/F'(q1)=1/2, divide both density endpoints by two.
    """
    rates = [2**(j+1)-1 for j in range(1, cutoff+1)]
    density = Q(0)
    for j, rate in enumerate(rates):
        coefficient = Q(1)
        for k, other in enumerate(rates):
            if k != j:
                coefficient *= Q(other, other-rate)
        density += coefficient*rate*Q(1, 1 << rate)
    error = Q(2*3*7, 2**cutoff)
    lo, hi = (density-error)/2, (density+error)/2
    scale = 10**6
    lower = lo.numerator*scale//lo.denominator
    upper = -((-hi.numerator*scale)//hi.denominator)
    assert lower > 0
    return {'status': 'certified coefficient enclosure, not a variance enclosure',
            'path_cutoff': cutoff, 'scale': scale,
            'a1_lower_integer': lower, 'a1_upper_integer': upper}


def verify():
    for L in range(1, 13):
        m = 2**L-1
        direct = sum(sum(2**d-1 > s for d in range(1, L+1))**2 for s in range(m))
        pairs = sum(min(2**d-1, 2**e-1) for d in range(1, L+1) for e in range(1, L+1))
        assert direct == pairs == 6*2**L-L*L-4*L-6
    for m in range(1, 201):
        assert 1+Q(3*(m-1), m)+Q(2*(m-1)**2, m*m) <= 6
    direct = direct_seven()
    return {'status': 'exact finite diagnostics; asymptotic proof in notes/repair-clt.md',
            'direct_seven_node_heaps': direct,
            'dyadic_sensitivity_identity_checked_through_L': 12,
            'a1': a1_certificate(),
            'exact_moments': [exact_tail_moments(h) for h in range(1, 6)]}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify', action='store_true')
    ap.parse_args()
    print(json.dumps(verify(), indent=2, sort_keys=True))
