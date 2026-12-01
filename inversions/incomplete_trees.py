"""Cross-level inversions on complete binary trees with a partial last level.

See notes/incomplete-trees.md. Levels are depths from the root. For n nodes
let H=floor(log2 n), m=n-2^H+1 last-level nodes and alpha=m/2^H in (0,1].

* complete_mean(n): exact E I(n) by exponential path races grouped by
  spine/perfect-subtree path profiles: O(H^4) arithmetic for the spine
  profiles plus O(H) perfect-subtree means of O(k^5) each, so O(H^6)
  arithmetic operations and no Theta(n) preprocessing.
* direct_pair_mean(n): independent pair-by-pair race sum (small n only).
* leading(alpha): F(alpha)=c+(1/3-D/2)alpha(1-alpha)/(1+alpha)^2.
* limit_variance(alpha, K, L): block-variance approximation V_K(alpha).
* sample(n, rng): exact integer-ticket sampler of the uniform heap law.

Float values are binary64 and not certified. Exact values use Fraction.
"""
import argparse
import hashlib
import json
import random
import sys
from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path

from inversions.heap_level_inversions import (distribution, moments,
                                              perfect_mean_by_pairs)
from inversions.limit_constant import constant, probability
from inversions.variance_limit import block_variance

ROOT = Path(__file__).parent


def depth(v):
    return (v+1).bit_length()-1


def subtree_sizes(n):
    sizes = [1]*n
    for v in range(n-1, 0, -1):
        sizes[(v-1)//2] += sizes[v]
    return sizes


def subtree_size(n, v):
    """Size of v's subtree in the n-node complete tree, in O(log n) steps."""
    size, lo, hi = 0, v, v
    while lo < n:
        size += min(hi, n-1)-lo+1
        lo, hi = 2*lo+1, 2*hi+2
    return size


def fill(n):
    """(H, m, alpha) with alpha=m/2^H as an exact Fraction."""
    H = n.bit_length()-1
    m = n-2**H+1
    return H, m, Fraction(m, 2**H)


def race_table(xs, ys, exact):
    """Q[p][q]=P(Y-path finishes q phases before X-path finishes p phases).

    xs, ys are rate sequences of two independent sums of exponentials.
    Forward visit probabilities of the two-phase race lattice.
    """
    one, zero = (Fraction(1), Fraction(0)) if exact else (1.0, 0.0)
    LX, LY = len(xs), len(ys)
    visit = [[zero]*(LY+1) for _ in range(LX+1)]
    visit[0][0] = one
    step_y = [[zero]*(LY+1) for _ in range(LX)]  # (i, q-1) -> (i, q)
    for i in range(LX):
        for j in range(LY):
            f = visit[i][j]
            if not f:
                continue
            x, y = xs[i], ys[j]
            py = f*Fraction(y, x+y) if exact else f*y/(x+y)
            step_y[i][j+1] = py
            visit[i][j+1] += py
            visit[i+1][j] += f-py
        # j == LY: Y finished; X transitions are irrelevant to step_y.
    Q = [[zero]*(LY+1) for _ in range(LX+1)]
    for q in range(1, LY+1):
        acc = zero
        for p in range(1, LX+1):
            acc += step_y[p-1][q]
            Q[p][q] = acc
    return Q


def perfect_rates(k):
    return [2**(j+1)-1 for j in range(k, -1, -1)]


def complete_mean(n, exact=True, by_height=False):
    """Exact E I(n) for the complete binary tree on n nodes (heap shape).

    by_height=True instead uses levels = height above the deepest leaf of
    the vertex's own subtree (a comparison convention, see the note).
    """
    H = n.bit_length()-1
    one, zero = (Fraction(1), Fraction(0)) if exact else (1.0, 0.0)
    spine = [n-1]
    while spine[-1]:
        spine.append((spine[-1]-1)//2)
    spine.reverse()

    def perfect_height(v):
        return subtree_size(n, v).bit_length()-1  # size 2^(k+1)-1

    def off_child(i):
        """Root of the perfect subtree hanging off spine[i], or None."""
        w, c = spine[i], spine[i+1]
        o = 4*w+3-c  # sibling: left 2w+1 <-> right 2w+2
        return o if o < n else None

    def perfect_mean(k):
        return perfect_mean_by_pairs(k, exact) if k >= 1 else zero

    total = zero
    for i in range(len(spine)-1):
        o = off_child(i)
        if o is not None:
            total += perfect_mean(perfect_height(o))
    for a in range(len(spine)-1):
        o = off_child(a)
        if o is None:
            continue
        k = perfect_height(o)
        ys = perfect_rates(k)
        ykeys = [-(k-q+1) if by_height else a+q for q in range(len(ys)+1)]
        spine_rates = [subtree_size(n, v) for v in spine[a+1:]]
        # X profiles: (rates, list of (step, level key, count)); a smaller
        # key is a shallower level (depth, or minus height).
        profiles = [(spine_rates,
                     [(p, -(H-a-p) if by_height else a+p, 1)
                      for p in range(1, len(spine_rates)+1)])]
        for p in range(1, len(spine_rates)):
            o2 = off_child(a+p)
            if o2 is None:
                continue
            k2 = perfect_height(o2)
            xs = spine_rates[:p]+perfect_rates(k2)
            profiles.append((xs, [(p+q, -(k2-q+1) if by_height else a+p+q,
                                   2**(q-1))
                                  for q in range(1, k2+2)]))
        for xs, ends in profiles:
            Q = race_table(xs, ys, exact)
            for p, dx, cx in ends:
                for q in range(1, len(ys)+1):
                    dy = ykeys[q]
                    if dx < dy:
                        total += cx*2**(q-1)*Q[p][q]
                    elif dx > dy:
                        total += cx*2**(q-1)*(one-Q[p][q])
    return total


def direct_pair_mean(n, by_height=False):
    """Independent check: sum P(deeper rings first) over every vertex pair."""
    sizes = subtree_sizes(n)
    heights = [0]*n
    for v in range(n-1, 0, -1):
        heights[(v-1)//2] = max(heights[(v-1)//2], heights[v]+1)

    def level(v):
        return -heights[v] if by_height else depth(v)

    def path(w, u):
        rates = []
        while u != w:
            rates.append(sizes[u])
            u = (u-1)//2
        return rates[::-1]

    def ancestors(u):
        out = [u]
        while u:
            u = (u-1)//2
            out.append(u)
        return out

    @cache
    def first(xs, ys):
        """P(sum Exp(xs) < sum Exp(ys)), independent sums, by recursion."""
        if not xs:
            return Fraction(1)
        if not ys:
            return Fraction(0)
        x, y = xs[0], ys[0]
        return (Fraction(x, x+y)*first(xs[1:], ys)
                + Fraction(y, x+y)*first(xs, ys[1:]))

    total = Fraction(0)
    for u in range(n):
        au = ancestors(u)
        for v in range(n):
            if level(u) >= level(v):
                continue
            av = set(ancestors(v))
            if u in av:
                continue
            w = next(x for x in au if x in av)
            total += first(tuple(path(w, v)), tuple(path(w, u)))
    return total


@cache
def constants(R=30, K=60, rmax=40):
    """c and D=sum_{r>=1} 2^(1-2r) P(S'_{r-1}<S_r); binary64, not certified."""
    c, _ = constant(R, K)
    D = sum(2.0**(1-2*r)*probability(r, r-1, K) for r in range(1, rmax+1))
    return c, D


def leading(alpha):
    c, D = constants()
    alpha = float(alpha)
    return c+(1/3-D/2)*alpha*(1-alpha)/(1+alpha)**2


def class_weights(alpha, L):
    """Per-n densities of full and short vertices with local height s<=L."""
    phi = [alpha*2.0**(-s)/(1+alpha) for s in range(L+1)]
    psi = [(1-alpha)*2.0**(-s-1)/(1+alpha) for s in range(L+1)]
    return phi, psi


def limit_variance(alpha, K=8, L=48):
    """V_K(alpha), the two-type block variance (not a certified value).

    A block vertex of local height r is compared with every other class.
    Full height s sits at depth H-s, short height s at depth H-1-s. The
    signed coefficient is +weight if the block vertex is deeper, -weight if
    shallower, and 0 at equal depth (mirrors variance_limit.block_variance).
    """
    alpha = float(alpha)
    phi, psi = class_weights(alpha, L)

    def sign(du, dv):  # depths relative to H
        return (du > dv)-(du < dv)

    def full(r, s):  # block vertex full, depth -r
        return phi[s]*sign(-r, -s)+psi[s]*sign(-r, -1-s)

    def short(r, s):  # block vertex short, depth -1-r
        return phi[s]*sign(-1-r, -s)+psi[s]*sign(-1-r, -1-s)

    value = 0.0
    if alpha > 0:
        value += 2*alpha*block_variance(K, L, signed=full)
    if alpha < 1:
        value += (1-alpha)*block_variance(K, L, signed=short)
    return value/(1+alpha)


def sample(n, rng, sizes=None):
    """One exact draw of I(n) using integer tickets and a Fenwick tree."""
    sizes = sizes or subtree_sizes(n)
    tree = [0]*(n+1)

    def add(v, w):
        i = v+1
        while i <= n:
            tree[i] += w
            i += i & -i
    top = 1 << n.bit_length()
    H = n.bit_length()-1
    assigned = [0]*(H+2)
    add(0, sizes[0])
    inversions = 0
    for remaining in range(n, 0, -1):
        ticket = rng.randrange(remaining)
        pos, step = 0, top
        while step:
            nxt = pos+step
            if nxt <= n and tree[nxt] <= ticket:
                ticket -= tree[nxt]
                pos = nxt
            step >>= 1
        v = pos  # 0-based vertex
        add(v, -sizes[v])
        for c in (2*v+1, 2*v+2):
            if c < n:
                add(c, sizes[c])
        d = depth(v)
        inversions += sum(assigned[d+1:])
        assigned[d] += 1
    return inversions


class Tickets:
    """Deterministic RNG stand-in that replays one ticket sequence."""
    def __init__(self, seq):
        self.seq = iter(seq)

    def randrange(self, k):
        return next(self.seq)


def monte_carlo(n, trials, seed):
    rng = random.Random(seed)
    sizes = subtree_sizes(n)
    xs = [sample(n, rng, sizes) for _ in range(trials)]
    mean = sum(xs)/trials
    centered = [x-mean for x in xs]
    m2 = sum(c*c for c in centered)/(trials-1)
    m3 = sum(c**3 for c in centered)/trials
    m4 = sum(c**4 for c in centered)/trials
    se_var = ((m4-m2*m2*(trials-3)/(trials-1))/trials)**0.5
    H, m, alpha = fill(n)
    return {'n': n, 'alpha': float(alpha), 'trials': trials, 'seed': seed,
            'mean_over_n2': mean/n**2, 'var_over_n3': m2/n**3,
            'var_over_n3_se': se_var/n**3, 'skewness': m3/m2**1.5,
            'excess_kurtosis': m4/m2**2-3}


def verify():
    checks = {}
    # 0. O(log n) subtree sizes used by complete_mean agree with the array.
    for n in range(1, 300):
        assert [subtree_size(n, v) for v in range(n)] == subtree_sizes(n), n
    checks['subtree_size_n_lt_300'] = True
    # 1. Brute force (factorial enumeration via distribution) and frontier DP.
    for n in range(1, 61):
        if n <= 30 or n % 7 == 0:
            if n <= 40:
                p, _ = distribution(n)
                ref = Fraction(sum(i*c for i, c in enumerate(p)), sum(p))
            else:
                ref = Fraction(moments(n)['mean'])
            assert complete_mean(n) == ref, n
            assert abs(complete_mean(n, False)-float(ref)) < 1e-9*max(1, ref), n
    checks['profile_mean_equals_frontier_dp'] = 'n<=30 and 7|n<=56'
    for n in range(2, 24):
        assert complete_mean(n) == direct_pair_mean(n), n
        assert (complete_mean(n, by_height=True)
                == direct_pair_mean(n, by_height=True)), n
    checks['profile_mean_equals_direct_pairs'] = 'n=2..23, both conventions'
    # 2. Sampler: every ticket path for n<=6 reproduces the exact law.
    for n in range(1, 7):
        hist = {}
        for seq in product(*[range(k) for k in range(n, 0, -1)]):
            x = sample(n, Tickets(seq))
            hist[x] = hist.get(x, 0)+1
        p, _ = distribution(n)
        scale = Fraction(factorial(n), sum(p))
        assert hist == {i: c*scale for i, c in enumerate(p) if c}, n
    checks['sampler_exhaustive'] = 'n=1..6'
    # 3. F matches c at perfect endpoints; V_K matches the perfect block value.
    c, D = constants()
    assert leading(1) == c and leading(0) == c
    for K in (2, 4):
        perfect = block_variance(K, 40)
        assert abs(limit_variance(1, K, 40)-perfect) < 1e-15
        assert abs(limit_variance(0, K, 40)-perfect) < 1e-15
    checks['endpoint_agreement'] = 'F(0)=F(1)=c, V_K(0)=V_K(1)=v_K'
    # 4. Exact data approach F: residual/n stays bounded for n in [256,1023].
    worst = max(abs(float(complete_mean(n, False))/n**2-leading(fill(n)[2]))*n
                for n in range(256, 1024, 37))
    assert worst < 1.0, worst
    checks['max_n_times_mean_residual_256_1023'] = worst
    # 5. Height-convention levels have the constant limit c (H=12 samples).
    gap = max(abs(complete_mean(n, False, True)/n**2-c)
              for n in (4096, 4607, 5460, 6143, 7167, 8191))
    assert gap < 2e-4, gap
    checks['max_abs_height_convention_minus_c_H12'] = gap
    # 6. Stored artifact: exact means and small exact variances recompute.
    stored = json.loads((ROOT/'results/incomplete-trees.json').read_text())
    for n, value in stored['means']['exact_means'].items():
        assert str(complete_mean(int(n))) == value, n
    for row in stored['exact_variance']:
        if row['n'] <= 40:
            assert moments(row['n'])['variance'] == row['variance'], row['n']
    checks['stored_artifact'] = 'exact means n<=64, exact variances n<=40'
    return checks


def next_order(n, mean=None):
    """(F(alpha) n^2 - E I(n))/n using a float mean."""
    mean = complete_mean(n, False) if mean is None else float(mean)
    return (leading(fill(n)[2])*n*n-mean)/n


def mean_report(exact_max, keep=64):
    """Exact means for n<=exact_max: digest, per-height residual ranges."""
    digest = hashlib.sha256()
    exact, blocks = {}, {}
    for n in range(1, exact_max+1):
        H, m, alpha = fill(n)
        mean = complete_mean(n)
        digest.update(f'{n}:{mean}\n'.encode())
        if n <= keep:
            exact[n] = str(mean)
        g = next_order(n, mean)
        b = blocks.setdefault(H, {'H': H, 'n_range': [n, n], 'max_abs_mean_over_n2_minus_F': 0.0,
                                  'next_order_min': g, 'next_order_max': g,
                                  'samples': []})
        b['n_range'][1] = n
        b['max_abs_mean_over_n2_minus_F'] = max(
            b['max_abs_mean_over_n2_minus_F'], abs(float(mean)/n**2-leading(alpha)))
        b['next_order_min'] = min(b['next_order_min'], g)
        b['next_order_max'] = max(b['next_order_max'], g)
        if H >= 4 and m % 2**(H-4) == 0:
            b['samples'].append({'n': n, 'alpha': str(alpha),
                                 'mean_over_n2': float(mean)/n**2,
                                 'F_alpha': leading(alpha), 'next_order': g})
    return {'exact_max': exact_max,
            'sha256_of_lines_n_colon_mean': digest.hexdigest(),
            'exact_means': exact, 'by_height': list(blocks.values())}


ORBIT_ALPHAS = [(1, 3, 2), (2, 3, 2), (1, 5, 4), (2, 5, 4), (3, 5, 4),
                (4, 5, 4), (1, 7, 3), (2, 7, 3), (4, 7, 3), (3, 7, 3),
                (5, 7, 3), (6, 7, 3)]


def orbit_table(heights=range(8, 25)):
    """Next-order term along m=floor(alpha 2^H) for rational alpha."""
    rows = []
    for a, b, period in ORBIT_ALPHAS:
        values = {H: next_order(2**H+a*2**H//b-1) for H in heights}
        top = max(heights)
        top -= (top-min(heights)) % period
        rows.append({'alpha': f'{a}/{b}', 'binary_period': period,
                     'next_order_by_H': values,
                     'increment_per_level_at_top':
                         (values[top]-values[top-period])/period})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--exact-max', type=int, default=0,
                        help='exact E I(n) for every n<=N (digest + ranges)')
    parser.add_argument('--orbits', action='store_true',
                        help='next-order term along rational fill fractions')
    parser.add_argument('--variance-alphas', type=int, default=0,
                        help='evaluate V_K on this many alpha grid points')
    parser.add_argument('--block-height', type=int, default=8)
    parser.add_argument('--cutoff', type=int, default=48)
    parser.add_argument('--mc', type=int, nargs='*', default=[])
    parser.add_argument('--trials', type=int, default=200)
    parser.add_argument('--seed', type=int, default=20261130)
    parser.add_argument('--exact-variance', type=int, nargs='*', default=[])
    args = parser.parse_args()
    out = {'arithmetic': 'Fraction where marked exact; otherwise binary64, '
                         'not certified'}
    c, D = constants()
    out['c'], out['D'] = c, D
    out['amplitude_A'] = 1/3-D/2
    out['max_F_minus_c'] = (1/3-D/2)/8
    if args.verify:
        out['checks'] = verify()
    if args.exact_max:
        out['means'] = mean_report(args.exact_max)
    if args.orbits:
        out['orbits'] = orbit_table()
    if args.variance_alphas:
        k = args.variance_alphas
        out['variance_limit'] = [
            {'alpha': i/k, 'K': args.block_height, 'L': args.cutoff,
             'V_K': limit_variance(i/k, args.block_height, args.cutoff)}
            for i in range(k+1)]
    if args.exact_variance:
        out['exact_variance'] = []
        for n in args.exact_variance:
            r = moments(n)
            out['exact_variance'].append({
                'n': n, 'alpha': float(fill(n)[2]), 'variance': r['variance'],
                'var_over_n3': float(Fraction(r['variance']))/n**3})
    if args.mc:
        out['monte_carlo'] = [monte_carlo(n, args.trials, args.seed+n)
                              for n in args.mc]
    json.dump(out, sys.stdout, indent=1, allow_nan=False)
    print()


if __name__ == '__main__':
    main()
