"""Mean constants and exact moments for perfect b-ary heaps (b >= 2).

See notes/branching-factor.md. Float outputs do not certify rounding error.
"""
import argparse
import json
from fractions import Fraction
from math import factorial, prod


def size(b, height):
    if b < 2 or height < 0:
        raise ValueError("Require b >= 2 and height >= 0")
    return (b**(height+1)-1)//(b-1)


def race_probability(b, r, s, K, exact=False):
    if not (b >= 2 and 0 <= s < r <= K):
        raise ValueError("Require b >= 2 and 0 <= s < r <= K")
    cast = Fraction if exact else float
    previous = [cast(0)]*(K-s+2)
    rates = [size(b, k) for k in range(K+1)]
    for i in range(r, K+1):
        row = [cast(1)]
        for j in range(s, K+1):
            u, v = rates[i], rates[j]
            pu = Fraction(u, u+v) if exact else u/(u+v)
            pv = Fraction(v, u+v) if exact else v/(u+v)
            row.append(pu*previous[j-s+1]+pv*row[-1])
        previous = row
    return previous[-1]


def mean_by_pairs(b, height, exact=True):
    total = Fraction(0) if exact else 0.0
    for a in range(height):
        for d in range(a+1, height):
            for e in range(d+1, height+1):
                pairs = (b-1)*b**(d+e-a-1)
                total += pairs*race_probability(b, height-d, height-e,
                                                height-a-1, exact)
    return total


def truncation_bound(b, R, K):
    """Generalized outer-row and centered path-tail bounds; exact rational."""
    q = Fraction(1, b*b)
    row_sum = q**(R+1)*((R+1)-R*q)/(1-q)**2
    outer = Fraction(b-1, b)*row_sum/(1-Fraction(1, b**(R+2)))
    path = min(Fraction(2, b**K*(b-1)**2),
               Fraction(R*(R+1), 2*(b*b-1)*b**(2*K)))
    return outer+path


def constant(b, R=16, K=32, exact=False):
    if not (b >= 2 and 1 <= R <= K):
        raise ValueError("Require b >= 2 and 1 <= R <= K")
    total = Fraction(0) if exact else 0.0
    for r in range(1, R+1):
        for s in range(r):
            weight = Fraction((b-1)**2, b**(r+s+2))
            if not exact:
                weight = float(weight)
            total += weight*race_probability(b, r, s, K, exact)
    error = truncation_bound(b, R, K)
    return total, error


def level_moments(b, height):
    """Independent integer DP: totals of 1, I and I^2 by assigned level counts."""
    n = size(b, height)
    initial = (1,)+(0,)*height
    layer = {initial: (1, 0, 0)}
    for _ in range(n-1):
        nxt = {}
        for state, (w, first, second) in layer.items():
            for d in range(1, height+1):
                available = b*state[d-1]-state[d]
                if not available:
                    continue
                delta = sum(state[d+1:])
                new = list(state)
                new[d] += 1
                new = tuple(new)
                x, y, z = nxt.get(new, (0, 0, 0))
                nxt[new] = (x+available*w,
                            y+available*(first+delta*w),
                            z+available*(second+2*delta*first+delta*delta*w))
        layer = nxt
    return layer[tuple(b**d for d in range(height+1))]


def verify():
    from inversions.heap_level_inversions import moments
    from inversions.limit_constant import probability, constant as binary_constant
    for h in range(2, 7):
        w, first, second = level_moments(2, h)
        old = moments(size(2, h))
        assert w == old['heaps']
        assert Fraction(first, w) == Fraction(old['mean'])
        assert Fraction(second, w)-Fraction(first, w)**2 == Fraction(old['variance'])
    for b, h in ((2, 0), (2, 1), (3, 2), (3, 3), (4, 2), (5, 2)):
        n = size(b, h)
        w, first, _ = level_moments(b, h)
        hooks = prod(size(b, h-d)**(b**d) for d in range(h+1))
        assert w == factorial(n)//hooks, (b, h)
        assert Fraction(first, w) == mean_by_pairs(b, h), (b, h)
    for r in range(1, 5):
        for s in range(r):
            assert race_probability(2, r, s, 6, True) == probability(r, s, 6, True)
    assert constant(2, 5, 8, True) == binary_constant(5, 8, True)
    from inversions.limit_constant import outer_tail_bound, path_tail_bound
    for R in range(1, 6):
        for K in range(R, 8):
            assert truncation_bound(2, R, K) == outer_tail_bound(R)+path_tail_bound(R, K)
    for b in range(2, 9):
        for h in range(7):
            for k in range(h+1):
                density_sum = sum(
                    b**(k-r+h-s)*min(size(b, r), size(b, s))
                    for r in range(k+1) for s in range(h+1))
                assert density_sum <= 12*size(b, k)*size(b, h)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--branching', type=int, nargs='+', default=[2, 3, 4, 8, 16, 32, 64])
    p.add_argument('--R', type=int, default=16)
    p.add_argument('--K', type=int, default=32)
    p.add_argument('--exact', action='store_true')
    p.add_argument('--verify', action='store_true')
    args = p.parse_args()
    if args.verify:
        verify()
    rows = []
    for b in args.branching:
        value, bound = constant(b, args.R, args.K, args.exact)
        rows.append({'b': b, 'c_estimate': float(value),
                     'b_squared_times_c': float(b*b*value),
                     'analytic_truncation_bound': float(bound),
                     'exact_value': str(value) if args.exact else None})
    print(json.dumps({'R': args.R, 'K': args.K,
                      'rounding_certified': args.exact,
                      'verification_passed': args.verify, 'constants': rows}, indent=2))
