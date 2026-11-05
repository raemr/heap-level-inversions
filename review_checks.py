"""Independent checks written for the adversarial review (standard library).

These deliberately avoid the project's clock-based machinery where possible:
a permutation brute force, a discrete sequential-removal sampler, and direct
evaluation of exact moments. See notes/adversarial-review.md.
"""
import argparse
import json
import random
import sys
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import sqrt

from heap_level_inversions import distribution, perfect_mean_by_pairs

C_MIDPOINT = Fraction("0.0275450710344168816415129528058277138757406140593921656")
BETA_MIDPOINT = (Fraction("0.194728829890971617")+Fraction("0.194728831022249200"))/2


def brute_force_seven():
    """All 80 heaps of the 7-node tree: I-polynomial and BFS total inversions."""
    n = 7
    depth = [(v+1).bit_length()-1 for v in range(n)]
    cross, total = Counter(), Counter()
    for p in permutations(range(1, n+1)):
        if all(p[(v-1)//2] < p[v] for v in range(1, n)):
            cross[sum(1 for u in range(n) for v in range(n)
                      if depth[u] < depth[v] and p[u] > p[v])] += 1
            total[sum(1 for u in range(n) for v in range(u+1, n)
                      if p[u] > p[v])] += 1
    poly = lambda c: [c[i] for i in range(max(c)+1)]
    return {'cross_level_polynomial': poly(cross),
            'bfs_total_inversion_polynomial': poly(total)}


def q_hook_quotient_seven():
    """[7]_q! / ([7]_q [3]_q^2) as an integer coefficient list."""
    def mul(a, b):
        r = [0]*(len(a)+len(b)-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i+j] += x*y
        return r

    def div(a, b):
        a = a[:]
        q = [0]*(len(a)-len(b)+1)
        for i in range(len(q)-1, -1, -1):
            q[i] = a[i+len(b)-1]//b[-1]
            for j, y in enumerate(b):
                a[i+j] -= q[i]*y
        assert not any(a)
        return q
    num = [1]
    for k in range(1, 8):
        num = mul(num, [1]*k)
    return div(num, mul([1]*7, mul([1]*3, [1]*3)))


def sample_discrete(h, rng):
    """Uniform heap by removing an available root with probability t_u/N."""
    n = 2**(h+1)-1
    sub = [0]*n
    for v in range(n-1, -1, -1):
        sub[v] = 1+sum(sub[c] for c in (2*v+1, 2*v+2) if c < n)
    depth = [(v+1).bit_length()-1 for v in range(n)]
    available, assigned, inversions = [0], [0]*(h+1), 0
    for _ in range(n):
        ticket = rng.randrange(sum(sub[v] for v in available))
        for index, v in enumerate(available):
            if ticket < sub[v]:
                break
            ticket -= sub[v]
        available.pop(index)
        inversions += sum(assigned[d] for d in range(depth[v]+1, h+1))
        assigned[depth[v]] += 1
        available.extend(c for c in (2*v+1, 2*v+2) if c < n)
    return inversions


def sampler_check(trials, seed=20261104):
    rng = random.Random(seed)
    rows = []
    for h, exact_mean, exact_var in [(3, Fraction(159, 40), Fraction(5095331, 686400)),
                                     (4, None, Fraction(42293847026385701, 520533032448000))]:
        xs = [sample_discrete(h, rng) for _ in range(trials)]
        m = sum(xs)/trials
        v = sum((x-m)**2 for x in xs)/(trials-1)
        row = {'n': 2**(h+1)-1, 'trials': trials, 'sample_mean': m,
               'sample_variance': v, 'exact_variance': float(exact_var),
               'variance_z': (v-float(exact_var))/(v*sqrt(2/(trials-1)))}
        if exact_mean is not None:
            row['exact_mean'] = float(exact_mean)
            row['mean_z'] = (m-float(exact_mean))/sqrt(v/trials)
        rows.append(row)
    return rows


def mean_remainder(max_height=14):
    """E[I_h] - (c n^2 - beta n), using the exact pair-race mean."""
    rows, previous = [], None
    for h in range(2, max_height+1):
        n = 2**(h+1)-1
        delta = perfect_mean_by_pairs(h, exact=True)-C_MIDPOINT*n*n+BETA_MIDPOINT*n
        rows.append({'h': h, 'n': n, 'remainder': float(delta),
                     'increment': None if previous is None else float(delta-previous)})
        previous = delta
    return rows


def shape_check(max_n=127):
    """Skewness and two-sigma tails of the exact distributions."""
    rows = []
    for n in (15, 31, 63, 127):
        if n > max_n:
            break
        coefficients, _ = distribution(n)
        total = sum(coefficients)
        m = sum(i*c for i, c in enumerate(coefficients))/Fraction(total)

        def moment(k):
            return sum((i-m)**k*c for i, c in enumerate(coefficients))/Fraction(total)
        var = moment(2)
        sd = sqrt(float(var))
        rows.append({'n': n, 'skewness': float(moment(3))/float(var)**1.5,
                     'skewness_times_sqrt_n': float(moment(3))/float(var)**1.5*sqrt(n),
                     'excess_kurtosis': float(moment(4))/float(var)**2-3,
                     'upper_two_sigma_mass': sum(c for i, c in enumerate(coefficients)
                                                 if i > float(m)+2*sd)/total,
                     'lower_two_sigma_mass': sum(c for i, c in enumerate(coefficients)
                                                 if i < float(m)-2*sd)/total})
    return rows


# ---- Sumset track (origin/main 56091af), independent of the sumset_*.py code ----

def mundhra_from_pseudocode(x, y):
    """Algorithm 1 of arXiv:2504.16393v1 transcribed from the paper's own
    pseudocode (low[] array, ip/cp pointers), not from sumset_ranks.py.
    Returns (advancing comparisons, cp_end of last row, ip_0, sum of the
    nonnegative slack terms cp_end[i]-ip[i+1] that Theorem 15 drops)."""
    n = len(x)
    z, low, ip = [], [x[i] + y[0] for i in range(n)], 0
    advances, slack, ip0 = 0, 0, 0
    for i in range(n):
        cp = ip
        ip_next = ip
        for j in range(n):
            s = x[i] + y[j]
            while cp < len(z) and z[cp] <= s:
                cp += 1
                advances += 1
            z.insert(cp, s)
            if i + 1 < n and s <= low[i + 1]:
                ip_next = cp
        if i + 1 < n:
            slack += cp - ip_next
        ip = ip_next
    assert z == sorted(a + b for a in x for b in y)
    return advances, cp, ip0, slack


def mundhra_check(sizes=(3, 5, 8, 13, 21)):
    """T_adv = cp_end - ip_0 + sum(slack): dropping slack LOWER-bounds T_adv,
    so Theorem 15's telescoping gives a lower, not an upper, bound. On the
    separated family the advances alone exceed the claimed 2n^2 total."""
    rows = []
    for n in sizes:
        x, y = list(range(n)), [n * j for j in range(n)]
        adv, cp_end, ip0, slack = mundhra_from_pseudocode(x, y)
        assert adv == cp_end - ip0 + slack
        assert adv == (n ** 3 + n) // 2 - 1
        rows.append({'n': n, 'advances': adv, 'telescoped_part': cp_end - ip0,
                     'dropped_slack': slack, 'claimed_total_bound': 2 * n * n})
        assert n < 4 or adv > 2 * n * n
    return rows


def _piecewise_integral_q_squared(N):
    """Exact integral over x in [0,1] of sum_k |I_k ∩ [x,x+1]|^2 for the N
    equal-width buckets I_k=[2k/N,2(k+1)/N) of [0,2]: the shared-endpoint
    collision probability for two sums x+Y, x+Y' with Y,Y' iid U[0,1]."""
    w = Fraction(2, N)
    edges = [k * w for k in range(N + 1)]
    # breakpoints of x where some bucket edge equals x or x+1
    pts = sorted({Fraction(0), Fraction(1)} | {e for e in edges if 0 <= e <= 1}
                 | {e - 1 for e in edges if 0 <= e - 1 <= 1})
    total = Fraction(0)
    for a, b in zip(pts, pts[1:]):
        # on (a,b) each q_k(x) is affine; integrate its square exactly by
        # Simpson on an affine-squared (quadratic) integrand
        def f(xv):
            return sum((min(xv + 1, edges[k + 1]) - max(xv, edges[k])) ** 2
                       for k in range(N)
                       if min(xv + 1, edges[k + 1]) > max(xv, edges[k]))
        m = (a + b) / 2
        total += (b - a) / 6 * (f(a) + 4 * f(m) + f(b))
    return total


def linear_bucket_exact(max_n=8):
    """Exact E[sum_k B_k^2] for equal-width buckets, iid U[0,1] axes, N=n^2
    buckets, against the note's dependence-safe bound 3N-2."""
    rows = []
    for n in range(2, max_n + 1):
        N = n * n
        w = Fraction(2, N)
        def tri(t):
            t = max(Fraction(0), min(Fraction(2), t))
            return t * t / 2 if t <= 1 else 1 - (2 - t) ** 2 / 2
        p = [tri((k + 1) * w) - tri(k * w) for k in range(N)]
        assert sum(p) == 1
        indep = sum(v * v for v in p)
        shared = _piecewise_integral_q_squared(N)
        assert shared <= Fraction(2, N)
        exact = N + n * n * (n - 1) ** 2 * indep + 2 * n * n * (n - 1) * shared
        assert exact <= 3 * N - 2
        rows.append({'n': n, 'exact_E_sum_B2': str(exact),
                     'exact_div_n2': float(exact / N),
                     'shared_collision_prob_times_N': float(shared * N),
                     'note_bound_div_n2': (3 * N - 2) / N})
    return rows


def repair_with_clipping(max_n=4):
    """Repair lemma of sumset-rank-certificates §1 with out-of-range
    predictions, exercising the clipping step the repo test leaves out."""
    import heapq
    from itertools import permutations, product
    cases = 0
    for n in range(1, max_n + 1):
        for preds in product(range(-2, n + 2), repeat=n):
            d = max(abs(preds[r] - r) for r in range(n))
            for values in permutations(range(n)):
                buckets = [[] for _ in range(n)]
                for v in values:
                    buckets[min(n - 1, max(0, preds[v]))].append(v)
                flat = [v for b in buckets for v in b]
                width = min(n, 2 * d + 1)
                heap, out = flat[:width], []
                heapq.heapify(heap)
                for v in flat[width:]:
                    out.append(heapq.heappop(heap)); heapq.heappush(heap, v)
                while heap:
                    out.append(heapq.heappop(heap))
                assert out == list(range(n))
                cases += 1
    return cases


def verify():
    seven = brute_force_seven()
    assert seven['cross_level_polynomial'] == [48, 24, 8]
    hook = q_hook_quotient_seven()
    assert len(hook)-1 == 11
    # The BFS reading's total inversion count is NOT the q-hook quotient.
    assert seven['bfs_total_inversion_polynomial'] != hook
    remainder = mean_remainder(10)
    increments = [r['increment'] for r in remainder if r['increment'] is not None]
    # Remainder increases by about 0.2 per level: a genuine log term.
    assert all(0.18 < x < 0.21 for x in increments)
    mundhra = mundhra_check()
    buckets = linear_bucket_exact()
    clipped = repair_with_clipping()
    return {'seven_node': seven, 'q_hook_quotient': hook,
            'mundhra_slack': mundhra, 'linear_bucket_exact': buckets,
            'repair_clipping_cases': clipped}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--trials', type=int, default=100000)
    parser.add_argument('--max-height', type=int, default=14)
    parser.add_argument('--max-n', type=int, default=127)
    args = parser.parse_args()
    out = {'verification': verify() if args.verify else None,
           'sampler': sampler_check(args.trials),
           'mean_remainder': mean_remainder(args.max_height),
           'shape': shape_check(args.max_n)}
    print(json.dumps(out, indent=2, allow_nan=False))
    print('Checks complete.', file=sys.stderr)
