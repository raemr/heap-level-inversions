"""Finite-block evaluations of the variance-limit formula (standard library)."""
import argparse
import json
from fractions import Fraction
from functools import cache
from math import fsum, prod


def pair_types(K):
    """(endpoint heights r,s, LCA height t, ordered-pair multiplicity)."""
    for r in range(K+1):
        for s in range(K+1):
            if r == s:
                yield r, s, r, 2**(K-r)
            else:
                yield r, s, max(r, s), 2**(K-min(r, s))
            for t in range(max(r, s)+1, K+1):
                yield r, s, t, 2**(K+t-r-s-1)


def block_variance(K, L, exact=False, weight=None, signed=None):
    """v_K with all infinite paths cut at L; float output is not certified.

    signed(r, s), if given, replaces the coefficient of the outside height-s
    survival function for a block vertex of height r (s=r allowed).
    """
    if not 0 <= K < L:
        raise ValueError('Require 0 <= K < L')
    cast = Fraction if exact else float
    add = sum if exact else fsum
    rates = [2**(j+1)-1 for j in range(L+1)]

    @cache
    def laplace(lo, hi, rate):
        return prod((cast(rates[j])/cast(rates[j]+rate)
                     for j in range(lo, hi+1)), start=cast(1))

    survival = [[cast(0)]*(L+1) for _ in range(L+1)]
    for s in range(L+1):
        for k in range(s, L+1):
            survival[s][k] = prod((cast(rates[j])/cast(rates[j]-rates[k])
                                   for j in range(s, L+1) if j != k),
                                  start=cast(1))
    coefficients = []
    for r in range(K+1):
        coefficients.append([
            add((cast(1 if s > r else -1)/cast(2**(s+1))*survival[s][k]
                 *cast(1 if weight is None else weight(max(r,s), min(r,s)))
                 for s in range(k+1) if s != r) if signed is None else
                (cast(signed(r, s))*survival[s][k] for s in range(k+1)))
            *laplace(K+1, L, rates[k])
            for k in range(L+1)])

    @cache
    def shared_difference(t, a, b):
        # Accumulate joint_LT - marginal_LT_product without subtracting
        # nearly equal products or forming a ratio that can overflow.
        difference, marginal = cast(0), cast(1)
        for j in range(t, K+1):
            rate = rates[j]
            joint_factor = cast(rate)/cast(rate+a+b)
            marginal_factor = cast(rate*rate)/cast((rate+a)*(rate+b))
            delta = cast(rate*a*b)/cast((rate+a+b)*(rate+a)*(rate+b))
            difference = difference*joint_factor+marginal*delta
            marginal *= marginal_factor
        return difference

    @cache
    def covariance(r, s, t):
        terms = []
        for k, a in enumerate(rates):
            for ell, b in enumerate(rates):
                terms.append(coefficients[r][k]*coefficients[s][ell]
                             *laplace(r, t-1, a)*laplace(s, t-1, b)
                             *shared_difference(t, a, b))
        return add(terms)

    total = add(count*covariance(r, s, t) for r, s, t, count in pair_types(K))
    return total/cast(2**(K+1))


def tail_bound(K):
    """Minimum of upper-clock and root-increment remainder bounds."""
    return min(Fraction(2*K*K+9*K+15, 2**(K+1)),
               Fraction(28232, 3*4**K))


def truncation_bound(K, L):
    """Bound |v_K-v_K,L|, excluding floating-point arithmetic error."""
    d = 2**(K+1)
    epsilon = (2*(2**(K+2)-1)+0.5)*2.0**(-L)
    return 8*d**0.5*epsilon+d*epsilon**2


def direct_race_variance(K, L):
    """Independent exact check via joint races, for tiny K,L only."""
    n = 2**(K+1)-1
    heights = [K-((i+1).bit_length()-1) for i in range(n)]

    def probability(queries):
        rates, parents = [], []

        def append(rate, parent):
            rates.append(rate)
            parents.append(parent)
            return len(rates)-1

        internal = {}
        for u, _ in queries:
            path, p = [], u
            while p not in internal:
                path.append(p)
                if p == 0:
                    break
                p = (p-1)//2
            for v in reversed(path):
                internal[v] = append(2**(heights[v]+1)-1,
                                     None if v == 0 else internal[(v-1)//2])
        events = []
        for u, s in queries:
            own = internal[u]
            for j in range(K+1, L+1):
                own = append(2**(j+1)-1, own)
            other = None
            for j in range(s, L+1):
                other = append(2**(j+1)-1, other)
            first, last = (other, own) if s < heights[u] else (own, other)
            events.append((1 << first, 1 << last))

        @cache
        def race(mask):
            if any(mask & last and not mask & first for first, last in events):
                return Fraction(0)
            if all(mask & first for first, _ in events):
                return Fraction(1)
            frontier = [i for i, parent in enumerate(parents)
                        if not mask & (1 << i)
                        and (parent is None or mask & (1 << parent))]
            total = sum(rates[i] for i in frontier)
            return sum((Fraction(rates[i], total)*race(mask | (1 << i))
                        for i in frontier), Fraction(0))
        return race(0)

    terms = [(u, s) for u in range(n) for s in range(L+1) if s != heights[u]]
    mean = sum((Fraction(1, 2**(s+1))*probability([(u, s)])
                for u, s in terms), Fraction(0))
    second = sum((Fraction(1, 2**(s+t+2))*probability([(u, s), (v, t)])
                  for u, s in terms for v, t in terms), Fraction(0))
    return (second-mean**2)/2**(K+1)


def verify():
    for K in range(7):
        n = 2**(K+1)-1
        # Count actual vertex pairs by endpoint heights and LCA, independently.
        counts = {}
        for u in range(n):
            for v in range(n):
                a, b = u+1, v+1
                while a != b:
                    if a > b:
                        a //= 2
                    else:
                        b //= 2
                key = (K-((u+1).bit_length()-1), K-((v+1).bit_length()-1),
                       K-(a.bit_length()-1))
                counts[key] = counts.get(key, 0)+1
        assert counts == {(r, s, t): c for r, s, t, c in pair_types(K)}
    checks = []
    for K, L in [(0, 1), (0, 2), (1, 2)]:
        value = block_variance(K, L, True)
        assert value == direct_race_variance(K, L)
        assert abs(float(value)-block_variance(K, L)) < 1e-15
        checks.append({'K': K, 'L': L, 'exact_value': str(value)})
    return checks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--heights', type=int, nargs='+', default=[0, 1, 2, 4, 6, 8])
    parser.add_argument('--cutoff', type=int, default=48)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    checks = verify() if args.verify else []
    rows = [{'K': K, 'L': args.cutoff, 'v_K_approximation': block_variance(K, args.cutoff),
             'v_minus_v_K_bound': float(tail_bound(K)),
             'path_truncation_error_bound': truncation_bound(K, args.cutoff)}
            for K in args.heights]
    print(json.dumps({'arithmetic': 'binary64; numerical values are not certified',
                      'independent_exact_checks': checks, 'results': rows},
                     indent=2, allow_nan=False))
