"""Exact or certified Var(I_h) by a four-token clock race on height indices.

E[I_h^2] is a sum over ordered inversion-pair pairs (x,y),(x',y'). Four tokens
start at the root and follow the clock race; a token at a vertex either stops
there (its endpoint) or enters a child. Endpoint choices are summed, races are
weighted by exponential-clock probabilities. Once one endpoint of a pair has
stopped, the partner's remaining subtree contributes a closed-form count, and
pairs on disjoint vertex sets factor. O(h^3) states are reached.

Also reports the residual coefficients a_h, b_h, rho_h of the second-order
decomposition and model-dependent extrapolations of gamma (not certified).
"""
import argparse
import json
import sys
from fractions import Fraction as F
from itertools import product
from math import ceil
from pathlib import Path

from inversions.variance_certificate import Dyadic, Rational, recursive_variance, path_error
from inversions.mean_products import outward_decimal

RESULTS = Path(__file__).parent/'results'
PERMS = [(0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2),
         (2, 3, 0, 1), (3, 2, 0, 1), (2, 3, 1, 0), (3, 2, 1, 0)]


def canonical(groups):
    """groups: (height, tokens) per occupied vertex; pair and partner swaps."""
    return min(tuple(sorted((h, tuple(sorted(p[t] for t in toks))) for h, toks in groups))
               for p in PERMS)


class Race:
    """value(state)=sum over endpoint choices of P(all live pairs invert).

    Tokens 0,1 form pair 0 and tokens 2,3 pair 1 (ordered pairs). Values depend
    only on the heights in the state, so one instance serves every tree height.
    """
    def __init__(self, op):
        self.op = op
        self.memo = {}

    def value(self, state):
        if not state:
            return self.op.one
        hit = self.memo.get(state)
        if hit is not None:
            return hit
        op = self.op
        pairs = {t >> 1 for _, toks in state for t in toks}
        if len(pairs) == 2 and all(len({t >> 1 for t in toks}) == 1 for _, toks in state):
            # The two pairs occupy disjoint subtrees: independent clocks.
            parts = [canonical([(h, toks) for h, toks in state if toks[0] >> 1 == q])
                     for q in (0, 1)]
            result = op.mul(self.value(parts[0]), self.value(parts[1]))
            self.memo[state] = result
            return result
        total_rate = sum(2**(h+1)-1 for h, _ in state)
        result = op.zero
        for gi, (h, toks) in enumerate(state):
            others = [g for k, g in enumerate(state) if k != gi]
            branch = op.zero
            choices = (0,) if h == 0 else (0, 1, 2)  # stop, left child, right child
            for assign in product(choices, repeat=len(toks)):
                where = dict(zip(toks, assign))
                weight, removed, dead = 1, set(), False
                for t in toks:
                    if where[t] or t in removed:
                        continue
                    p = t ^ 1
                    if p in where:  # partner at this vertex: equal or ancestor pair
                        dead = True
                        break
                    # Partner still pending at height j: any endpoint below it
                    # finishes later; it inverts iff it is shallower (height>h).
                    j = next(hh for hh, tt in others if p in tt)
                    if j <= h:
                        dead = True
                        break
                    weight *= 2**(j-h)-1
                    removed |= {t, p}
                if dead:
                    continue
                new = []
                for hh, tt in others:
                    kept = tuple(x for x in tt if x not in removed)
                    if kept:
                        new.append((hh, kept))
                for c in (1, 2):
                    kept = tuple(t for t in toks if where[t] == c and t not in removed)
                    if kept:
                        new.append((h-1, kept))
                branch = op.add(branch, op.ratio(self.value(canonical(new)), weight, 1))
            result = op.add(result, op.ratio(branch, 2**(h+1)-1, total_rate))
        self.memo[state] = result
        return result

    def moments(self, h):
        first = self.value(canonical([(h, (0, 1))]))
        second = self.value(canonical([(h, (0, 1, 2, 3))]))
        return self.op.ratio(first, 1, 2), self.op.ratio(second, 1, 4)


def exact_variance(h, race=None):
    race = race or Race(Rational())
    mean, second = race.moments(h)
    return mean, second-mean*mean


def certified_variance(h, race):
    (mlo, mhi), (slo, shi) = race.moments(h)
    s = race.op.scale
    mlo, mhi, slo, shi = F(mlo, s), F(mhi, s), F(slo, s), F(shi, s)
    assert 0 <= mlo
    return (mlo, mhi), (slo-mhi*mhi, shi-mlo*mlo)


def certified_v():
    data = json.loads((RESULTS/'variance-certified.json').read_text())
    return F(data['lower_exact']), F(data['upper_exact'])


def interval(lo, hi, digits=24):
    return {'lower': outward_decimal(lo, digits), 'upper': outward_decimal(hi, digits, True)}


def residual_row(h, var):
    """a_h, b_h, rho_h with the existing certified mixed-covariance method."""
    from inversions.mixed_covariance import fast_projection_covariance
    L, bits = max(112, ceil(2.5*h)+80), max(256, 4*h+192)
    op = Dyadic(bits)
    n, d = 2**(h+1)-1, 2**(h+1)
    lo, hi = fast_projection_covariance(h, L, op)
    epsilon = F(4*(2**(h+2)-1)+1, 2**(L+1))
    error = 4*n*n*2**((h+2)//2)*epsilon
    clo, chi = F(lo, op.scale)-error, F(hi, op.scale)+error
    vl, vh = recursive_variance(h, L, op)
    vl, vh = F(vl, op.scale)-path_error(h, L), F(vh, op.scale)+path_error(h, L)
    var_lo, var_hi = var
    return {'h': h, 'L': L, 'bits': bits,
            'a_h': interval(clo/d-d*vh, chi/d-d*vl, 18),
            'b_h': interval(var_lo/d**2+d*vl-2*chi/d, var_hi/d**2+d*vh-2*clo/d, 18),
            'rho_h': interval(var_lo/d**2-d*vh, var_hi/d**2-d*vl, 18)}


def solve(rows, rhs):
    m = [r[:]+[b] for r, b in zip(rows, rhs)]
    k = len(m)
    for i in range(k):
        p = next(r for r in range(i, k) if m[r][i])
        m[i], m[p] = m[p], m[i]
        for r in range(k):
            if r != i and m[r][i]:
                f = m[r][i]/m[i][i]
                m[r] = [x-f*y for x, y in zip(m[r], m[i])]
    return [m[i][k]/m[i][i] for i in range(k)]


MODELS = {  # Var_h = sum coefficient*basis; the first two are v and gamma.
    'n3,n2,n,1': lambda n, h: [n**3, -n**2, n, 1],
    'n3,n2,n,1,1/n': lambda n, h: [n**3, -n**2, n, 1, F(1, n)],
    'n3,n2,nh,n,1': lambda n, h: [n**3, -n**2, n*h, n, 1],
    'n3,n2,n,h^2,h,1': lambda n, h: [n**3, -n**2, n, h*h, h, 1],
}


def extrapolate(var, heights):
    """Exact linear solves through consecutive interval midpoints (a model)."""
    mid = {h: (lo+hi)/2 for h, (lo, hi) in var.items()}
    out = {}
    for name, basis in MODELS.items():
        k = len(basis(F(3), 1))
        fits = []
        for h in heights:
            hs = range(h-k+1, h+1)
            if min(hs) < 2 or any(j not in mid for j in hs):
                continue
            sol = solve([[F(x) for x in basis(F(2**(j+1)-1), j)] for j in hs], [mid[j] for j in hs])
            fits.append({'last_height': h, 'v': outward_decimal(sol[0], 30),
                         'gamma': outward_decimal(sol[1], 24),
                         'next_coefficient': outward_decimal(sol[2], 12)})
        out[name] = fits
    return out


def verify():
    from inversions.heap_level_inversions import moments as frontier
    from inversions.variance_residual import exact_variances
    stored = exact_variances()
    exact, dyadic = Race(Rational()), Race(Dyadic(160))
    checks = []
    for h in range(1, 11):
        n = 2**(h+1)-1
        mean, var = exact_variance(h, exact)
        if h <= 3:  # independent full-frontier recurrence
            ref = frontier(n)
            assert str(mean) == ref['mean'] and str(var) == ref['variance'], h
        if 2 <= h <= 8:  # orbit/frontier exact variances stored in results/
            assert var == stored[n], h
        (mlo, mhi), (vlo, vhi) = certified_variance(h, dyadic)
        assert mlo <= mean <= mhi and vlo <= var <= vhi, h
        checks.append({'h': h, 'n': n, 'variance_over_n3': outward_decimal(var/n**3, 18)})
    assert exact_variance(1)[1] == 0
    return {'heights': checks, 'exact_states_reached': len(exact.memo)}


def report(max_height, exact_height, residual_heights):
    sys.setrecursionlimit(max(10000, 50*max_height))
    vlo, vhi = certified_v()
    exact_race = Race(Rational())
    race = Race(Dyadic(4*max_height+256))
    rows, var = [], {}
    for h in range(1, max_height+1):
        n = 2**(h+1)-1
        (mlo, mhi), (lo, hi) = certified_variance(h, race)
        row = {'h': h, 'n': n, 'states_reached_cumulative': len(race.memo)}
        if h <= exact_height:
            mean, exact = exact_variance(h, exact_race)
            assert lo <= exact <= hi and mlo <= mean <= mhi
            lo = hi = exact
            row['variance_exact'] = str(exact)
        var[h] = (lo, hi)
        row['variance'] = interval(lo, hi, 30)
        row['variance_over_n3'] = interval(lo/n**3, hi/n**3, 30)
        # gamma_h=n(v-Var/n^3), using the certified enclosure of v.
        row['gamma_h'] = interval(n*vlo-hi/n**2, n*vhi-lo/n**2, 24)
        if h > 1:
            row['x_h'] = interval((lo-2*var[h-1][1])/F(8)**h, (hi-2*var[h-1][0])/F(8)**h, 24)
        rows.append(row)
    return {'status': 'finite-height variances (exact or certified); limits and gamma unproved',
            'v_enclosure': interval(vlo, vhi, 28),
            'rows': rows,
            'residual_rows': [residual_row(h, var[h]) for h in residual_heights],
            'extrapolation_status': 'model-dependent fits through interval midpoints; not certified',
            'extrapolations': extrapolate(var, range(max(8, max_height-12), max_height+1, 4))}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify', action='store_true')
    p.add_argument('--max-height', type=int, default=12)
    p.add_argument('--exact-height', type=int, default=12)
    p.add_argument('--residual-heights', nargs='*', type=int, default=[])
    p.add_argument('--extended', action='store_true',
                   help='Committed schedule: Var to h=64, exact to h=16, residuals h=2..40')
    args = p.parse_args()
    if args.extended:
        args.max_height, args.exact_height, args.residual_heights = 64, 16, list(range(2, 41))
    if args.max_height < 1 or any(not 2 <= h <= args.max_height for h in args.residual_heights):
        p.error('require max-height>=1 and 2<=residual height<=max-height')
    out = {}
    if args.verify:
        out['verification'] = verify()
    out.update(report(args.max_height, args.exact_height, args.residual_heights))
    print(json.dumps(out, indent=2))
