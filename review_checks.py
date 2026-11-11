"""Independent checks written for the adversarial review (standard library).

These deliberately avoid the project's clock-based machinery where possible:
a permutation brute force, a discrete sequential-removal sampler, and direct
evaluation of exact moments. See notes/adversarial-review/README.md.
"""
import argparse
import json
import random
import sys
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import sqrt

from inversions.heap_level_inversions import distribution, perfect_mean_by_pairs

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


# ---- LOH swap-repair track (branch research/loh-repair, e704ee0), independent code ----

def loh_transport_matrix(H=24, J=60, prec=40):
    """Limiting level-transport matrix a[s][t] = p_s (F_s(q_t) - F_s(q_{t+1})) with
    q_t = -log(1 - 2^-t) and F_s the CDF of sum_{j>=s} Exp(2^(j+1)-1), by partial
    fractions in Decimal. Returns delta = sum_{s>t} a[s][t], mu, and the smallest
    long-pair difference a[i][j]-a[j][i] (j>=i+2) over entries above noise."""
    from decimal import Decimal as D, getcontext
    getcontext().prec = prec
    lam = [D(2) ** (j + 1) - 1 for j in range(H + J + 2)]
    def surv(s, x):
        tot = D(0)
        for j in range(s, s + J):
            c = D(1)
            for k in range(s, s + J):
                if k != j:
                    c *= lam[k] / (lam[k] - lam[j])
            tot += c * (-lam[j] * x).exp()
        return tot
    def cdf(s, t):
        return D(1) if t == 0 else D(1) - surv(s, -(D(1) - D(2) ** (-t)).ln())
    p = [D(2) ** (-s - 1) for s in range(H)]
    F = [[cdf(s, t) for t in range(H + 1)] for s in range(H)]
    a = [[p[s] * (F[s][t] - F[s][t + 1]) for t in range(H)] for s in range(H)]
    delta = sum(a[s][t] for s in range(H) for t in range(s))
    mu = 1 - sum(a[s][s] for s in range(H))
    noise = D(10) ** (-(prec - 8))
    # Heights beyond H are dropped, so delta is short by at most 2^-(H+1) and the
    # cut identity holds only up to that omitted mass; restrict the sign-pattern
    # check to pairs whose entries dominate the truncation.
    worst = min((a[i][j] - a[j][i] for i in range(H - 6) for j in range(i + 2, H - 6)
                 if a[i][j] + a[j][i] > noise), default=None)
    omitted = D(2) ** (-(H - 2))
    cut_ok = all(abs(sum(a[i][j] - a[j][i] for i in range(k + 1)
                         for j in range(k + 1, H) if j >= i + 2)
                     - (a[k + 1][k] - a[k][k + 1])) < omitted
                 for k in range(6))
    delta_ok = abs(delta - D('0.174300579944129')) < D(2) ** (-(H + 1)) + D(10) ** (-(prec - 8))
    return {'delta': str(delta)[:16], 'mu': str(mu)[:14], 'delta_within_truncation': delta_ok,
            'min_long_pair_margin': float(worst), 'cut_balance_identity': cut_ok}


def loh_rank_tail(n, sizes, k):
    """P(label at a vertex > k) for a uniform heap; sizes = subtree sizes on the
    root path including both endpoints. Brute-force verified below."""
    from math import comb
    tot = Fraction(0)
    for i, t in enumerate(sizes):
        b = Fraction(1)
        for j, u in enumerate(sizes):
            if j != i:
                b *= Fraction(u, u - t)
        if t <= n - k:
            tot += b * Fraction(comb(n - k, t), comb(n, t))
    return tot


def loh_down_movers(max_h=10):
    """Exact E[D_h] (vertices whose label exceeds the top rank of their level's
    block) and the remainder E[D_h] - delta n, whose increments should approach
    -eta = -0.221136258 if the claimed expansion holds."""
    from itertools import permutations
    for n in range(1, 8):
        hist, cnt = [{} for _ in range(n)], 0
        for a in permutations(range(1, n + 1)):
            if all(a[(i - 1) // 2] < a[i] for i in range(1, n)):
                cnt += 1
                for v, x in enumerate(a):
                    hist[v][x] = hist[v].get(x, 0) + 1
        sizes_all = [1] * n
        for w in range(n - 1, 0, -1):
            sizes_all[(w - 1) // 2] += sizes_all[w]
        for v in range(n):
            path, u = [], v
            while True:
                path.append(sizes_all[u])
                if u == 0:
                    break
                u = (u - 1) // 2
            for k in range(n + 1):
                assert loh_rank_tail(n, path, k) == Fraction(
                    sum(c for x, c in hist[v].items() if x > k), cnt)
    delta = Fraction('0.174300579944129')
    rows, prev = [], None
    for h in range(1, max_h + 1):
        n = 2 ** (h + 1) - 1
        ed = sum(2 ** (h - s) * loh_rank_tail(n, [2 ** (j + 1) - 1 for j in range(s, h + 1)],
                                              2 ** (h - s + 1) - 1) for s in range(1, h + 1))
        r = float(ed - delta * n)
        rows.append({'h': h, 'n': n, 'E_D_minus_delta_n': r,
                     'increment': None if prev is None else r - prev})
        prev = r
    return rows


def loh_excess_fifteen():
    """n=15: every heap with S > D violates the long-pair sign pattern, and
    E[S-D] = 2/429. S by BFS over arbitrary swaps of depth words (root fixed)."""
    from collections import deque
    h, n, k = 3, 15, 4
    depth_of_rank = [None] + [r.bit_length() - 1 for r in range(1, n + 1)]
    target = tuple(depth_of_rank[r] for r in range(1, n + 1))[1:]
    dist, q = {target: 0}, deque([target])
    while q:
        w = q.popleft()
        for i in range(len(w)):
            for j in range(i + 1, len(w)):
                if w[i] != w[j]:
                    x = list(w); x[i], x[j] = x[j], x[i]; x = tuple(x)
                    if x not in dist:
                        dist[x] = dist[w] + 1; q.append(x)
    r, w = [1] + [0] * h, [0]
    tot = sumS = sumD = bad = 0
    def rec(weight):
        nonlocal tot, sumS, sumD, bad
        if len(w) == n:
            S = dist[tuple(w[1:])]
            A = [[0] * k for _ in range(k)]
            for rank, cur in enumerate(w, 1):
                A[cur][depth_of_rank[rank]] += 1
            Dn = sum(A[c][t] for c in range(k) for t in range(c + 1, k))
            ok = all(A[h - i][h - j] >= A[h - j][h - i] for i in range(k) for j in range(i + 2, k))
            assert S >= Dn
            if S > Dn and ok:
                bad += weight
            tot += weight; sumS += weight * S; sumD += weight * Dn
            return
        for d in range(1, k):
            avail = 2 * r[d - 1] - r[d]
            if avail > 0:
                r[d] += 1; w.append(d); rec(weight * avail); w.pop(); r[d] -= 1
    rec(1)
    assert tot == 21964800 and bad == 0
    return {'E_S': str(Fraction(sumS, tot)), 'E_D': str(Fraction(sumD, tot)),
            'E_excess': str(Fraction(sumS - sumD, tot)), 'pattern_ok_with_excess': bad}


def loh_dst_tau(k):
    """Owner's tau_k model: random digital search tree, first 2^(k+1)-1
    insertions, depths > k aggregated, vacant top slots are down-movers to the
    deep bucket; expected (optimal swaps - downward movers). Exact."""
    from functools import lru_cache
    N, Q = 2 ** (k + 1) - 1, k + 1
    q = Q + 1
    @lru_cache(None)
    def cycle_max(flat):
        try:
            e = next(i for i, x in enumerate(flat) if x)
        except StopIteration:
            return 0
        a, b = divmod(e, q)
        best = -1
        def paths(v, seen, edges):
            nonlocal best
            if flat[v * q + a]:
                rem = list(flat)
                for x in edges + (v * q + a,):
                    rem[x] -= 1
                best = max(best, 1 + cycle_max(tuple(rem)))
            for u in range(q):
                if u not in seen and flat[v * q + u]:
                    paths(u, seen | {u}, edges + (v * q + u,))
        paths(b, {a, b}, (e,))
        return best
    states = {((1,), tuple([1] + [0] * (q * q - 1))): Fraction(1)}
    for rank in range(2, N + 1):
        t = rank.bit_length() - 1
        new = {}
        for (prof, A), pr in states.items():
            prof = list(prof) + [0]
            for d in range(1, len(prof)):
                vac = 2 * prof[d - 1] - prof[d]
                if vac <= 0:
                    continue
                np_ = prof[:]; np_[d] += 1
                while np_[-1] == 0:
                    np_.pop()
                B = list(A); B[min(d, Q) * q + t] += 1
                key = (tuple(np_), tuple(B))
                new[key] = new.get(key, 0) + pr * vac * Fraction(1, 2 ** d)
        states = new
    tau = Fraction(0)
    for (prof, A), pr in states.items():
        B = list(A); prof = list(prof) + [0] * q
        for d in range(Q):
            B[d * q + Q] += 2 ** d - prof[d]
        off = tuple(0 if i // q == i % q else x for i, x in enumerate(B))
        S = sum(off) - cycle_max(off)
        D = sum(B[c * q + t] for c in range(q) for t in range(c + 1, q))
        tau += pr * (S - D)
    return tau


# ---- Monotone-gap sorting (xy track, 9bd7199), independent of xy/ code ----

def monotone_gap_structure(trials=300, seed=20261105):
    """Independent check of two lemmas behind the O(n^2 log(W+1)) monotone-gap
    bound: for convex sorted Y, each pair of rows changes relative order at
    most once over their common reference levels; and the number of levels that
    still hold an unemitted entry after level l never exceeds W = 1+ceil(E/d)."""
    import random
    from math import ceil
    rng = random.Random(seed)
    worst_live, checks = 0, 0
    for _ in range(trials):
        n = rng.randint(2, 7)
        gaps = sorted(Fraction(rng.randint(0, 6), rng.randint(1, 3)) for _ in range(n - 1))
        y = [Fraction(0)]
        for g in gaps:
            y.append(y[-1] + g)
        x = sorted(Fraction(rng.randint(-20, 20), rng.randint(1, 4)) for _ in range(n))
        if y[-1] == y[0]:
            continue
        d = (y[-1] - y[0]) / (n - 1)
        e = [y[j] - y[0] - j * d for j in range(n)]
        W = 1 + ceil((max(e) - min(e)) / d)
        # one cluster suffices for the lemma: force X into [0, n*d) span-wise
        x = [v - x[0] for v in x]
        x = [v % (n * d) for v in x]
        x.sort()
        q = [int(v // d) for v in x]                 # oracle floor, allowed in a checker
        levels = {}
        for i in range(n):
            for j in range(n):
                levels.setdefault(q[i] + j, []).append((x[i] + y[j], i, j))
        # single crossing
        for i in range(n):
            for k in range(i + 1, n):
                common = [l for l in levels if 0 <= l - q[i] < n and 0 <= l - q[k] < n]
                signs = []
                for l in sorted(common):
                    a, b = (x[i] + y[l - q[i]], i), (x[k] + y[l - q[k]], k)
                    signs.append(a < b)
                assert sum(s1 != s2 for s1, s2 in zip(signs, signs[1:])) <= 1
                checks += 1
        # live levels under the uniform emission rule
        C = y[0] + min(e)
        for l in sorted(levels):
            threshold = C + (l + 1) * d
            live = sum(1 for m, entries in levels.items() if m <= l
                       and any(v >= threshold for v, _, _ in entries))
            assert live <= W
            worst_live = max(worst_live, live)
    return {'pair_crossing_checks': checks, 'max_live_levels_seen': worst_live}


# ---- Transport-sign proof and downward-mover expansion (253f682), independent ----

def loh_sign_proof_checks():
    """(a) inequality (1) of transport-sign at x=1/16 for g=2..5 with my own Y-path
    CDF, against the certified lower bounds; (b) eta=-rho'(2) and t=P(Y>2);
    (c) the finite/infinite coefficient-ratio identity used in downward-expansion;
    (d) its inequality (1) with exact rationals through h=9."""
    from decimal import Decimal as D, getcontext
    from math import comb
    getcontext().prec = 60
    J = 80  # tail mean 2^-80 keeps eta correct past 20 digits
    rates = [D(2) ** l for l in range(J)]
    coef = []
    for j in range(J):
        c = D(1)
        for k in range(J):
            if k != j:
                c *= rates[k] / (rates[k] - rates[j])
        coef.append(c)
    def surv(t):
        return sum(coef[j] * (-rates[j] * t).exp() for j in range(J))
    x = D(1) / 16
    margins = {}
    for g in range(2, 6):
        u = D(1) / 2 ** g
        val = (surv(u / (1 - x * u / 2)) - surv(2 * u * (1 - x / 2))) - u * surv((1 - x * u / 2) / u)
        margins[g] = float(val)
    assert margins[2] > 0.0010552 and margins[3] > 0.00065 and margins[4] > 1.509e-5 and margins[5] > 1.204e-7
    eta = sum(coef[j] * rates[j] ** 2 * (-2 * rates[j]).exp() for j in range(J))
    t = surv(D(2))
    assert str(eta).startswith('0.22113625810535364718092') and str(t).startswith('0.405596566679462902')
    for h in range(3, 7):
        m = 2 ** (h + 1)
        for j in range(h + 1):
            lam = 2 ** (j + 1) - 1
            prod = D(1)
            for k in range(h + 1, 300):
                prod *= 1 - D(lam) / (2 ** (k + 1) - 1)
            closed = D(1)
            for e in range(j + 1):
                closed *= 1 - D(2 ** e) / m
            assert abs(prod - closed) < D(10) ** -30
    worst = Fraction(0)
    for h in range(1, 10):
        m = 2 ** (h + 1)
        for r in range(1, h + 1):
            xq = Fraction(1, 2 ** r); y = 1 - xq; z = 1 / (m * xq)
            for j in range(r, h + 3):
                lam = 2 ** (j + 1) - 1
                H = Fraction(0)
                if j <= h and lam <= m * y:
                    pre = Fraction(1)
                    for e in range(j + 1):
                        pre *= 1 - Fraction(2 ** e, m)
                    H = pre * Fraction(comb(int(m * y), lam), comb(m - 1, lam)) / y ** lam
                A = xq * lam * (lam - 1) / (2 * m * y)
                worst = max(worst, abs(H - 1 + A) / (512 * 16 ** (j - r) * z * z))
    assert worst <= 1
    return {'sign_margins_x_1_16': margins, 'eta': str(eta)[:28], 't': str(t)[:20],
            'expansion_inequality_worst_ratio': float(worst)}


def unordered_drift_checks():
    """Test production functions against independently written finite oracles.

    This is not an independent reimplementation of the detector; that is
    supplied separately by xy_unordered_orbit from independent review pass 12.
    """
    from itertools import combinations_with_replacement
    from xy.sumset_unordered_drift import discover, _try_rotation, run
    from xy.sumset_quadratic_axis import Q2, SQRT2

    fixed = arbitrary = lifted = 0
    # Oracle: enumerate every start, using modular integer arithmetic only.
    # No production successor graph, defect identity, or candidate reduction.
    for modulus in range(2, 8):
        for n in range(1, 6):
            for values in combinations_with_replacement(range(modulus), n):
                support = sorted(set(values))
                residues = [Q2(Fraction(v, modulus)) for v in support]
                groups = [[i for i, v in enumerate(values) if v == s] for s in support]
                for step in range(modulus):
                    expected = any(tuple(sorted((start+j*step) % modulus for j in range(n))) == values
                                   for start in range(modulus))
                    counts = Counter()
                    order = _try_rotation(residues, groups, Q2(Fraction(step, modulus)), counts)
                    assert (order is not None) == expected, (modulus, values, step)
                    if order is not None:
                        assert sorted(order) == list(range(n))
                        assert all((values[order[j]]-values[order[j-1]]) % modulus == step
                                   for j in range(1, n))
                    assert counts['rotation_merge_decisions'] <= 2*len(support)
                    assert counts['orbit_visit_attempts'] <= n
                    fixed += 1
    # A different oracle: enumerate every permutation, including irrational
    # mixtures, and test constant consecutive differences on the circle.
    alphabet = [Q2(), Q2(Fraction(1, 3)), Q2(Fraction(1, 2)), SQRT2/4, (2-SQRT2)/3]
    for n in range(1, 6):
        for values in combinations_with_replacement(alphabet, n):
            expected = False
            for order in set(permutations(values)):
                differences = []
                for a, b in zip(order, order[1:]):
                    delta = b-a
                    if delta < 0:
                        delta += 1
                    differences.append(delta)
                if not differences or all(d == differences[0] for d in differences):
                    expected = True
                    break
            certificate, _ = discover(values, 1, 1)
            assert (certificate is not None) == expected, values
            if certificate is not None:
                permutation = certificate['permutation']
                assert sorted(permutation) == list(range(n))
                coords = certificate['coordinates']
                assert all(isinstance(a, int) and 0 <= a <= n+3*(n-1) for a in coords)
                assert all(values[permutation[j]] == certificate['shift']+
                           certificate['scale']*(coords[j]+certificate['alpha']*j)
                           for j in range(n))
                lifted += 1
            arbitrary += 1
    # Two permutations, same axis, irrational scale, repeated residues, and ties.
    d = Q2(3, 1)
    y = [Q2(-10**25, 7)+d*(a+Fraction(2, 3)*j)
         for j, a in enumerate((0, 6, 1, 4, 0, 2, 5))]
    x = [Q2(v) for v in (0, 0, -3, 2, 7, 11, 15)]
    expected = sorted((a+b, i, j) for i, a in enumerate(sorted(x))
                      for j, b in enumerate(sorted(y)))
    for order in (y[::-1], y[2:]+y[:2]):
        output, counts = run(x, order, d, 1)
        assert output == expected and counts['path'] == 'unordered_drift'
    return {'fixed_rotation_checks': fixed, 'exhaustive_permutation_multisets': arbitrary,
            'forward_certificate_checks': lifted, 'independent_full_sorts': 2}
def _simple_cycles(q):
    from itertools import combinations, permutations
    out = []
    for l in range(2, q + 1):
        for verts in combinations(range(q), l):
            for perm in permutations(verts[1:]):
                cyc = (verts[0],) + perm
                out.append(tuple(zip(cyc, cyc[1:] + cyc[:1])))
    return out


_CYCLES = {}


def loh_exact_swaps(A):
    """Minimum arbitrary swaps for a balanced color matrix: mass minus the maximum
    number of simple cycles in a decomposition, found by DFS over the explicit
    list of simple cycles of K_q (a different search from the project's)."""
    from functools import lru_cache
    q = len(A)
    cycles = _CYCLES.setdefault(q, _simple_cycles(q))
    flat = tuple(A[i][j] if i != j else 0 for i in range(q) for j in range(q))

    @lru_cache(None)
    def best(rem):
        if not any(rem):
            return 0
        e = next(i for i, x in enumerate(rem) if x)
        a, b = divmod(e, q)
        res = -10 ** 9
        for cyc in cycles:
            if (a, b) in cyc and all(rem[i * q + j] for i, j in cyc):
                r = list(rem)
                for i, j in cyc:
                    r[i * q + j] -= 1
                res = max(res, 1 + best(tuple(r)))
        return res
    c = best(flat)
    assert c >= 0, 'unbalanced'
    return sum(flat) - c


def _loh_D(A):
    return sum(A[i][j] for i in range(len(A)) for j in range(i))


def _loh_B(A, b=None):
    q = len(A)
    stop = q if b is None else b + 1
    return sum((j - i) * max(0, A[j][i] - A[i][j]) for i in range(stop) for j in range(i + 2, q))


def loh_greedy_swaps(A):
    """The repair planner of repair-localization.md Section 6, reimplemented from
    the prose: reciprocal two-cycles, then interval cycles i->j->j-1->...->i in
    increasing (i, j), then fallback cycles found by following the least positive
    successor from the least nonempty row. Returns the swap count R(A)."""
    q = len(A)
    R = [[A[i][j] if i != j else 0 for j in range(q)] for i in range(q)]
    cost = [0]

    def take(cyc):
        edges = list(zip(cyc, cyc[1:] + cyc[:1]))
        m = min(R[i][j] for i, j in edges)
        for i, j in edges:
            R[i][j] -= m
        cost[0] += m * (len(cyc) - 1)
    for i in range(q):
        for j in range(i + 1, q):
            take([i, j])
    for i in range(q):
        for j in range(i + 2, q):
            take([i] + list(range(j, i, -1)))
    while any(any(r) for r in R):
        v = next(i for i in range(q) if any(R[i]))
        path, pos = [], {}
        while v not in pos:
            pos[v] = len(path)
            path.append(v)
            v = next(j for j in range(q) if R[v][j])
        take(path[pos[v]:])
    return cost[0]


def loh_localization_lemmas(trials=25, seed=9):
    """Inequalities (1), (2), (8) and balanced-addition monotonicity of
    repair-localization.md on random balanced matrices, with the equality case
    of (2) (no bad long pair touching the collapsed colors) tested exactly."""
    import random
    rng = random.Random(seed)

    def collapse(A, b):
        q = len(A)
        C = [[0] * (q - b) for _ in range(q - b)]
        for i in range(q):
            for j in range(q):
                C[max(0, i - b)][max(0, j - b)] += A[i][j]
        return C

    def rand(q, cycles):
        A = [[0] * q for _ in range(q)]
        for _ in range(cycles):
            cyc = rng.sample(range(q), rng.randrange(2, q + 1))
            w = rng.randrange(1, 3)
            for i, j in zip(cyc, cyc[1:] + cyc[:1]):
                A[i][j] += w
        return A
    eq = ineq = greedy_gap = 0
    for q in range(3, 6):
        for _ in range(trials):
            A = rand(q, 4)
            S = loh_exact_swaps(A)
            E = S - _loh_D(A)
            Rg = loh_greedy_swaps(A)
            assert 0 <= E <= _loh_B(A)
            assert S <= Rg <= _loh_D(A) + _loh_B(A)
            greedy_gap = max(greedy_gap, Rg - S)
            for b in range(0, q - 2):
                C = collapse(A, b)
                Ec = loh_exact_swaps(C) - _loh_D(C)
                assert 0 <= E - Ec <= _loh_B(A, b)
                if any(A[j][i] > A[i][j] for i in range(b + 1) for j in range(i + 2, q)):
                    ineq += 1
                else:
                    assert E == Ec
                    eq += 1
            T = rand(q, 1)
            AT = [[A[i][j] + T[i][j] for j in range(q)] for i in range(q)]
            assert S <= loh_exact_swaps(AT) <= S + loh_exact_swaps(T)
    return {'equality_cases': eq, 'inequality_cases': ineq, 'max_greedy_minus_optimum': greedy_gap}


def loh_exact_finite(h):
    """Exact E[S_h], E[D_h], E[R_h] (greedy) and E[B(A_h)] for the uniform heap of
    height h, by a DP over rooted ideals recording level profiles at the block
    boundaries (the transport matrix is a function of those profiles)."""
    n = 2 ** (h + 1) - 1
    depth = [(v + 1).bit_length() - 1 for v in range(n)]
    size = [1] * n
    for v in range(n - 1, 0, -1):
        size[(v - 1) // 2] += size[v]
    bounds = {2 ** (t + 1) - 1 for t in range(h)}

    def profile(mask):
        p = [0] * (h + 1)
        v = 0
        while mask:
            if mask & 1:
                p[depth[v]] += 1
            mask >>= 1
            v += 1
        return tuple(p)
    last = 2 ** h - 1
    states = {(1, (profile(1),)): 1}
    for j in range(1, last):
        nxt = {}
        for (mask, prof), w in states.items():
            m, v = mask, 0
            while m:
                if m & 1:
                    for c in (2 * v + 1, 2 * v + 2):
                        if c < n and not (mask >> c) & 1:
                            nm = mask | (1 << c)
                            key = (nm, prof + ((profile(nm),) if (j + 1) in bounds else ()))
                            nxt[key] = nxt.get(key, 0) + w * size[c]
                m >>= 1
                v += 1
        states = nxt
    denom = 1
    for j in range(1, last):
        denom *= (n - j)
    dist = {}
    for (mask, prof), w in states.items():
        dist[prof] = dist.get(prof, 0) + w
    assert sum(dist.values()) == denom
    q = h + 1
    tot = {'S': 0, 'D': 0, 'R': 0, 'B': 0}
    for prof, w in dist.items():
        prof = prof + (tuple(2 ** d for d in range(q)),)
        A = [[0] * q for _ in range(q)]
        prev = (0,) * q
        for t, p in enumerate(prof):
            for d in range(q):
                A[h - d][h - t] += p[d] - prev[d]
            prev = p
        S, D, R, B = loh_exact_swaps(A), _loh_D(A), loh_greedy_swaps(A), _loh_B(A)
        assert D <= S <= R <= D + B
        for k, v in zip('SDRB', (S, D, R, B)):
            tot[k] += w * v
    return {k: Fraction(v, denom) for k, v in tot.items()}


def loh_stopped_profile_sensitivity():
    """Section 2 of repair-localization.md on the seven-node tree: deleting one
    address changes the stopped ideal by at most one deletion and one addition
    (level counts by at most one); replacing one changes level counts by at most
    two. Also: the hook process gives every one of the 80 heap orders mass 1/80."""
    from itertools import product
    n = 7
    depth = [(v + 1).bit_length() - 1 for v in range(n)]

    def park(stream, k):
        occ = set()
        for a in stream:
            path, v = [], a
            while True:
                path.append(v)
                if v == 0:
                    break
                v = (v - 1) // 2
            for v in reversed(path):
                if v not in occ:
                    occ.add(v)
                    break
            if len(occ) == k:
                break
        return occ

    def prof(s):
        p = [0, 0, 0]
        for v in s:
            p[depth[v]] += 1
        return p
    dels = reps = 0
    for stream in product(range(n), repeat=4):
        for k in (1, 2, 3, 4):
            base = park(stream, k)
            for pos in range(4):
                d = park(stream[:pos] + stream[pos + 1:], k)
                assert len(base - d) <= 1 and len(d - base) <= 1
                assert max(abs(x - y) for x, y in zip(prof(base), prof(d))) <= 1
                dels += 1
                for a2 in range(n):
                    r = park(stream[:pos] + (a2,) + stream[pos + 1:], k)
                    assert max(abs(x - y) for x, y in zip(prof(base), prof(r))) <= 2
                    reps += 1
    size = [7, 3, 3, 1, 1, 1, 1]
    count = [0]

    def rec(ideal, p):
        if len(ideal) == n:
            assert p == Fraction(1, 80)
            count[0] += 1
            return
        for v in range(n):
            if v not in ideal and (v == 0 or (v - 1) // 2 in ideal):
                rec(ideal | {v}, p * Fraction(size[v], n - len(ideal)))
    rec(frozenset(), Fraction(1))
    assert count[0] == 80
    return {'deletions': dels, 'replacements': reps}


def loh_uniform_error_bounds(max_h=10, L=70):
    """Section 3 of repair-localization.md: for every height r and block boundary
    k <= n/2, |N_r P(R <= k) - N_r P(T_r <= q_t)| <= 4 sqrt(k) + 3 + N_r exp(-n/8)
    (exact rank CDF against the limit path CDF), and the reverse-flow bound (4)
    E A_ji <= N r_g. Returns the worst observed ratios to the bounds."""
    from decimal import Decimal, getcontext
    from math import sqrt, exp
    getcontext().prec = 50

    def lam(l):
        return 2 ** (l + 1) - 1

    def surv(r, t):
        rates = [lam(l) for l in range(r, r + L)]
        s = Decimal(0)
        for j, lj in enumerate(rates):
            c = Decimal(1)
            for k, lk in enumerate(rates):
                if k != j:
                    c *= Decimal(lk) / Decimal(lk - lj)
            s += c * (-Decimal(lj) * t).exp()
        return s
    worst = rev = 0.0
    checks = 0
    for h in range(2, max_h + 1):
        n = 2 ** (h + 1) - 1
        for r in range(h + 1):
            Nr = 2 ** (h - r)
            sizes = [lam(l) for l in range(r, h + 1)]
            for t in range(1, h + 1):
                k = 2 ** (h - t + 1) - 1
                if k > n // 2:
                    continue
                fin = 1 - loh_rank_tail(n, sizes, k)
                qt = -(Decimal(1) - Decimal(2) ** (-t)).ln()
                lim = 1 - surv(r, qt)
                err = float(abs(Decimal(fin.numerator) / Decimal(fin.denominator) - lim)) * Nr
                bound = 4 * sqrt(k) + 3 + Nr * exp(-n / 8)
                assert err <= bound
                worst = max(worst, err / bound)
                checks += 1
        for i in range(h - 1):
            N = 2 ** (h - i)
            for j in range(i + 2, h + 1):
                g = j - i
                sizes = [lam(l) for l in range(j, h + 1)]
                EA = 2 ** (h - j) * (loh_rank_tail(n, sizes, N - 1) - loh_rank_tail(n, sizes, 2 * N - 1))
                rg = min(1.0, 8 * 2 ** (-g) * exp(-2 ** (g - 3)))
                assert float(EA) <= N * rg
                rev = max(rev, float(EA) / (N * rg))
    return {'boundary_checks': checks, 'worst_error_over_bound': worst, 'worst_reverse_flow_ratio': rev}


def xy_drift_discovery(trials=150, seed=3):
    """Section 6 of xy/notes/sumset-lattice-drift.md reimplemented with exact
    rationals: capped Euclid on second differences never rejects a promised
    input, returns an exact certificate with alpha in [0,1) and span at most
    B + 2(n-1), uses at most 2(n-2) + 2 log2(2B) + 4 divisions, terminates on
    arbitrary rational input, and reproduces the note's two examples."""
    import random
    from math import floor, log2

    def discover(y, p):
        n, divisions = len(y), 0
        B = n ** p
        if n <= 2:
            return 'affine', divisions
        C = [y[j + 2] - 2 * y[j + 1] + y[j] for j in range(n - 2)]
        H = max(abs(c) for c in C)
        if H == 0:
            return 'affine', divisions
        eps, g = H / (2 * B), H
        for c in C:
            a, b = (g, abs(c)) if g >= abs(c) else (abs(c), g)
            while b != 0:
                if b < eps:
                    return None, divisions
                qq = floor(a / b)
                assert 0 <= qq <= 2 * B
                a, b = b, a - qq * b
                divisions += 1
            g = a
        k = [c / g for c in C]
        assert all(x.denominator == 1 and abs(x) <= 2 * B for x in k)
        beta = (y[1] - y[0]) / g
        if abs(beta) > B + 2:
            return None, divisions
        l = floor(beta)
        alpha = beta - l
        Z = [0, 0]
        for kj in k:
            Z.append(int(kj) + 2 * Z[-1] - Z[-2])
        Rr = [Z[j] + l * j for j in range(n)]
        m = min(Rr)
        if max(Rr) - m > B + 2 * (n - 1):
            return None, divisions
        A = [r - m for r in Rr]
        tau = y[0] + g * m
        assert all(y[j] == tau + g * (A[j] + alpha * j) for j in range(n))
        return (tau, g, alpha, A), divisions
    rng = random.Random(seed)
    accepted = 0
    for _ in range(trials):
        n, p = rng.randrange(3, 40), rng.choice([1, 2])
        B = n ** p
        d = Fraction(rng.randrange(1, 10 ** 6), rng.randrange(1, 10 ** 6))
        tau = Fraction(rng.randrange(-10 ** 9, 10 ** 9), rng.randrange(1, 10 ** 4))
        alpha = Fraction(rng.randrange(0, 2001), 1000)
        kk = rng.choice([1, 1, 2, 3, 7])
        A = [kk * rng.randrange(0, B // kk + 1) for _ in range(n)]
        res, divs = discover([tau + d * (A[j] + alpha * j) for j in range(n)], p)
        assert res is not None and divs <= 2 * (n - 2) + 2 * log2(2 * B) + 4
        if res != 'affine':
            _, g, al, A2 = res
            assert g > 0 and 0 <= al < 1 and min(A2) == 0 and max(A2) <= B + 2 * (n - 1)
            accepted += 1
    res, _ = discover([Fraction(6), Fraction(5), Fraction(0), Fraction(0)], 1)
    assert res[3] == [6, 5, 0, 0] and res[1] == 1 and res[2] == 0
    res, _ = discover([Fraction(0), Fraction(0), Fraction(1), Fraction(3) + Fraction(1, 10 ** 100)], 1)
    assert res is None
    for _ in range(trials):
        n = rng.randrange(3, 30)
        y = [Fraction(rng.randrange(-10 ** 6, 10 ** 6), rng.randrange(1, 10 ** 3)) for _ in range(n)]
        _, divs = discover(y, 1)
        assert divs <= 2 * (n - 2) + 2 * log2(2 * n) + 4
    return {'promised_nonaffine_accepted': accepted, 'examples_ok': True}


def loh_eta_tail_estimate(max_r=20, L=60):
    """Section 2 of downward-expansion.md (6abc322): majorants M_1, M_2, M_3 by
    exact summation; |eta_r - eta| <= 3100 * 2^-r from the hypoexponential
    series with rates 2^l - x/2 computed directly; coefficient bounds (2a)
    sampled. Returns the observed |eta_r - eta| / 2^-r, about 0.11."""
    from decimal import Decimal, getcontext
    getcontext().prec = 60
    M = [sum(Fraction(2) ** (k * l - l * (l + 1) // 2) for l in range(40)) for k in (1, 2, 3)]
    assert M[0] < 3 and M[1] < 7 and M[2] < 27

    def coeffs(x):
        rates = [Decimal(2) ** l - x / 2 for l in range(L)]
        b = []
        for l in range(L):
            c = Decimal(1)
            for k in range(L):
                if k != l:
                    c *= rates[k] / (rates[k] - rates[l])
            b.append(c)
        return rates, b

    def f_ft(x, t):
        rates, b = coeffs(x)
        f = sum(b[l] * rates[l] * (-rates[l] * t).exp() for l in range(L))
        ft = -sum(b[l] * rates[l] ** 2 * (-rates[l] * t).exp() for l in range(L))
        return f, ft
    eta = -f_ft(Decimal(0), Decimal(2))[1]
    assert str(eta).startswith('0.221136258105353647')
    worst = 0.0
    for r in range(1, max_r + 1):
        x = Decimal(2) ** (-r)
        t = -2 * (1 - x).ln() / x
        f, ft = f_ft(x, t)
        eta_r = -(ft + x / 2 * f) / (1 - x)
        err = abs(eta_r - eta)
        assert err <= 3100 * x
        worst = max(worst, float(err / x))
    wb = wd = 0.0
    for xi in range(0, 11):
        x = Decimal(xi) / 20
        _, b = coeffs(x)
        _, b2 = coeffs(x + Decimal('1e-20'))
        for l in range(12):
            w = Decimal(2) ** (-l * (l + 1) // 2)
            wb = max(wb, float(abs(b[l]) / (17 * w)))
            wd = max(wd, float(abs((b2[l] - b[l]) / Decimal('1e-20')) / (23 * w)))
    assert wb < 1 and wd < 1
    return {'M_bounds': [float(m) for m in M], 'worst_eta_gap_over_2^-r': worst,
            'worst_b_ratio': wb, 'worst_b_prime_ratio': wd}


def xy_unordered_orbit(trials=300, seed=7):
    """Section 7 of xy/notes/sumset-lattice-drift.md reimplemented with exact
    rationals and no import from xy/: anchor candidates, defect, forced start,
    traversal and integer lift; compared with brute force over permutations."""
    import random
    from itertools import permutations
    from math import floor

    def unordered(ys, d, p):
        n = len(ys)
        B = n ** p
        M = B + 2 * (n - 1)
        ymin = min(ys)
        if max(ys) - ymin > d * M:
            return None
        z = [(y - ymin) / d for y in ys]
        q = [floor(v) for v in z]
        r = [v - fl for v, fl in zip(z, q)]
        occ = {}
        for i, ri in enumerate(r):
            occ.setdefault(ri, []).append(i)
        R = sorted(occ)
        c = {ri: len(occ[ri]) for ri in R}
        a = R[0]
        for cand in R:
            h = (cand - a) % 1
            defect = sum(max(c[x] - c.get((x - h) % 1, 0), 0) for x in R)
            if defect > 1:
                continue
            start = next(x for x in R if c[x] - c.get((x - h) % 1, 0) > 0) if defect == 1 else a
            used = {x: 0 for x in R}
            cur, perm, ok = start, [], True
            for _ in range(n):
                if cur not in c or used[cur] >= c[cur]:
                    ok = False
                    break
                perm.append(occ[cur][used[cur]])
                used[cur] += 1
                cur = (cur + h) % 1
            if not ok:
                continue
            s = r[perm[0]]
            b = [q[perm[j]] - floor(s + j * h) for j in range(n)]
            m = min(b)
            A = [bj - m for bj in b]
            tau = ymin + d * (s + m)
            assert all(ys[perm[j]] == tau + d * (A[j] + h * j) for j in range(n))
            assert 0 <= max(A) <= B + 3 * (n - 1) and sorted(perm) == list(range(n))
            return perm, h, A
        return None

    def brute(ys, d):
        n = len(ys)
        r = [((y - min(ys)) / d) % 1 for y in ys]
        for perm in set(permutations(range(n))):
            if len({(r[perm[j + 1]] - r[perm[j]]) % 1 for j in range(n - 1)}) <= 1:
                return True
        return False
    rng = random.Random(seed)
    promised = agree = 0
    for _ in range(trials):
        n = rng.randrange(1, 7)
        B = n
        d = Fraction(rng.randrange(1, 50), rng.randrange(1, 50))
        tau = Fraction(rng.randrange(-1000, 1000), rng.randrange(1, 7))
        alpha = Fraction(rng.randrange(0, 25), 12)
        A = [rng.randrange(0, B + 1) for _ in range(n)]
        ys = [tau + d * (A[j] + alpha * j) for j in range(n)]
        rng.shuffle(ys)
        assert unordered(ys, d, 1) is not None
        promised += 1
    for _ in range(trials):
        n = rng.randrange(1, 6)
        ys = [Fraction(rng.randrange(0, 12), 6) for _ in range(n)]
        res = unordered(ys, Fraction(1), 1)
        assert (res is not None) == brute(ys, Fraction(1)) or (res is None and max(ys) - min(ys) > 3 * n - 2)
        agree += 1
    assert unordered([Fraction(0)] * 3 + [Fraction(10)], Fraction(1), 1) is not None
    trap = [Fraction(0), Fraction(1, 5), Fraction(2, 5), Fraction(1, 2), Fraction(7, 10)]
    assert unordered(trap, Fraction(1), 1) is None and not brute(trap, Fraction(1))
    return {'promised_accepted': promised, 'brute_force_agreements': agree, 'trap_rejected': True}


def rank_two_reduction_checks():
    """Self-review S2: production recovery tested with a new exhaustive oracle.

    The oracle below knows no hidden coordinates and imports no production
    relation helper. It enumerates rational relations, so its work is not
    evidence for the fast arbitrary-real oracle assumed by the theorem.
    This tests the implementation; it is not an independent reviewer.
    """
    from xy.sumset_rank_two_discovery import run_with_oracle
    calls = probes = cases = 0

    def exhaustive(values, bound):
        nonlocal calls, probes
        calls += 1
        # Test inputs and their affine differences are rational. Extracting
        # these exact fractions is verification only, not a RAM primitive.
        assert all(v.b == 0 for v in values)
        u, v, w = [z.a for z in values]
        if w == 0:
            return (0, 0, 1)
        for first in range(-bound, bound+1):
            for second in range(-bound, bound+1):
                probes += 1
                third = -(first*u+second*v)/w
                if third.denominator == 1 and abs(third) <= bound:
                    answer = (first, second, int(third))
                    if any(answer):
                        return answer
        return None

    fine = Fraction(1, 10**40+7)
    base = (Fraction(0), Fraction(2), 3*fine, 1+fine)
    x = [Fraction(-3, 7), Fraction(0), Fraction(0), Fraction(10**50)]
    for order in permutations(base):
        result, counts = run_with_oracle(x, order, exhaustive, 1)
        assert result is not None and counts['reason'] == 'rank_two_with_oracle'
        expected = sorted((a+b, i, j) for i, a in enumerate(sorted(x))
                          for j, b in enumerate(sorted(order)))
        assert [(v.a, i, j) for v, i, j in result] == expected
        assert all(v.b == 0 for v, _, _ in result)
        assert counts['relation_calls'] == len(order)
        cases += 1
    # Unmodified PSLQ's first Hermite rounding is unbounded despite a
    # norm-1 relation. Normalization of the input cancels in this ratio.
    magnitudes = []
    for bits in (8, 64, 256, 1024):
        epsilon = Fraction(1, 2**bits)
        ratio = -epsilon/(2*epsilon*epsilon)
        assert ratio == -2**(bits-1)
        assert -epsilon+epsilon == 0
        magnitudes.append(bits-1)
    return {'fine_rational_permutations': cases, 'exhaustive_oracle_calls': calls,
            'enumerated_relation_pairs': probes,
            'pslq_first_rounding_log2_magnitudes': magnitudes,
            'fast_arbitrary_real_oracle_verified': False}


def bounded_relation_checks():
    """Self-review S3: independent finite feasibility, not external review.

    The rational oracle enumerates two coefficients and solves for the third;
    the quadratic-field oracle takes a primitive cross product. Neither uses
    projected rows, bounded Euclid or any production relation helper. Finite
    agreement does not establish the arbitrary-real complexity theorem.
    """
    from xy.bounded_relations import bounded_relation
    from xy.sumset_quadratic_axis import Q2
    from xy.sumset_rank_two_discovery import run
    from itertools import product
    from math import gcd
    cases = accepted = rejected = 0
    reasons = {}
    for a, b, c in product(range(1, 8), repeat=3):
        for bound in (1, 2, 3):
            exists = any((u != 0 or v != 0 or a*u+b*v != 0)
                         and (a*u+b*v) % c == 0 and abs((a*u+b*v)//c) <= bound
                         for u in range(-bound, bound+1) for v in range(-bound, bound+1))
            answer, counts = bounded_relation((a, b, c), bound, coerce=Fraction)
            assert answer is not None or not exists, (a, b, c, bound)
            if answer is not None:
                assert any(answer) and max(map(abs, answer)) <= 4*bound
                assert a*answer[0]+b*answer[1]+c*answer[2] == 0
                accepted += 1
            else:
                rejected += 1
            reasons[counts['reason']] = reasons.get(counts['reason'], 0)+1
            cases += 1
    rng = random.Random(1855)
    cross_cases = 0
    for _ in range(60):
        a, b = ([rng.randrange(-20, 21) for _ in range(3)] for _ in range(2))
        m = (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
        divisor = gcd(*m)
        if divisor == 0:
            continue
        shortest = max(abs(v//divisor) for v in m)
        values = [Q2(aa, bb) for aa, bb in zip(a, b)]
        for bound in {shortest, max(1, (shortest-1)//4)}:
            answer, counts = bounded_relation(values, bound)
            if shortest <= bound:
                assert answer is not None
            if shortest > 4*bound:
                assert answer is None
            if answer is not None:
                assert any(answer) and max(map(abs, answer)) <= 4*bound
                assert sum(aa*k for aa, k in zip(a, answer)) == 0
                assert sum(bb*k for bb, k in zip(b, answer)) == 0
            cross_cases += 1
    for bits in (8, 64, 256, 1024):
        epsilon = Fraction(1, 2**bits)
        answer, counts = bounded_relation((1, epsilon, epsilon), 1, coerce=Fraction)
        assert answer is not None and answer[0]+epsilon*(answer[1]+answer[2]) == 0
        assert counts.get('contraction_rounds', 0) == 0
    full = 0
    fine = Fraction(1, 10**40+7)
    base = (Fraction(0), Fraction(2), 3*fine, 1+fine)
    x = [Fraction(-3, 7), Fraction(0), Fraction(0), Fraction(10**50)]
    for order in permutations(base):
        result, counts = run(x, order, 1)
        expected = sorted((a+b, i, j) for i, a in enumerate(sorted(x))
                          for j, b in enumerate(sorted(order)))
        assert [(v.a, i, j) for v, i, j in result] == expected
        assert all(v.b == 0 for v, _, _ in result)
        assert not counts['fallback_used'] and counts['oracle_cost_included']
        full += 1
    return {'rational_feasibility_cases': cases, 'accepted': accepted, 'rejected': rejected,
            'terminal_reasons': reasons, 'primitive_cross_product_checks': cross_cases,
            'tiny_scale_checks': 4, 'production_full_sort_permutations': full,
            'author_self_review': True}


def order_transformation_checks():
    """Self-review S4: separate finite enumeration for transformation claims."""
    from functools import lru_cache
    from itertools import combinations, combinations_with_replacement, product
    from math import factorial, prod
    from xy.sumset_order_transforms import integer_realization_for_checking
    growth_chains = 0
    axes = [(0,)+a for a in combinations(range(1, 10), 3)]
    for x, y in product(axes, repeat=2):
        if all(x[i+1] > x[i]+y[i] and y[i+1] > x[i]+y[i] for i in (1, 2)):
            for values in (x[1:], y[1:]):
                sums = [sum(v for bit, v in zip(mask, values) if bit) for mask in product((0, 1), repeat=3)]
                assert len(set(sums)) == 8
                assert all(values[i] > sum(values[:i]) for i in range(3))
            growth_chains += 1
    assert growth_chains > 0
    # The fixed lexicographic relaxation permits ties on the U recurrence.
    # Enumerate that different necessary system rather than testing only
    # strict chains again; the U superincreasing sequence starts at index 2.
    lex_chains = 0
    weak_axes = [(0,)+a for a in combinations_with_replacement(range(10), 3)]
    for x, y in product(weak_axes, repeat=2):
        if y[1] > x[1] and all(x[i+1] >= x[i]+y[i] and y[i+1] > x[i]+y[i] for i in (1, 2)):
            assert all(y[i] > sum(y[1:i]) for i in (1, 2, 3))
            assert x[2] > 0 and x[3] > x[2]
            lex_chains += 1
    assert lex_chains > growth_chains
    # Enumerate integer realizations directly, without the vertex solver or
    # the production signature helper. This is the known n=3 witness order.
    target = ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0),
              (0, 2), (2, 1), (1, 2), (2, 2))
    minimum = None
    for bound in range(1, 9):
        axes = [(0, a, b) for a, b in combinations(range(1, bound+1), 2)]
        for x, y in product(axes, repeat=2):
            records = [(a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y)]
            if len({v for v, i, j in records}) == 9 and tuple((i, j) for v, i, j in sorted(records)) == target:
                minimum = bound
                break
        if minimum is not None:
            break
    assert minimum == 8
    rng = random.Random(1858)
    cases = [([0, 0, 0], [0, 0, 0]), ([0, Fraction(1, 10**100), 1], [0, 1, 10**90])]
    cases += [(sorted(Fraction(rng.randrange(-15, 16), 7) for _ in range(3)),
               sorted(Fraction(rng.randrange(-15, 16), 11) for _ in range(3))) for _ in range(20)]
    pair_checks = 0
    for x, y in cases:
        xx, yy, counts = integer_realization_for_checking(x, y)
        for i, j, k, ell in product(range(3), repeat=4):
            old = x[i]+y[j]-x[k]-y[ell]
            new = xx[i]+yy[j]-xx[k]-yy[ell]
            assert (old > 0)-(old < 0) == (new > 0)-(new < 0)
            pair_checks += 1
    extensions = {}
    for n in (2, 3, 4):
        prerequisites = [0]*(n*n)
        for i, j in product(range(n), repeat=2):
            here = i*n+j
            if i:
                prerequisites[here] |= 1 << ((i-1)*n+j)
            if j:
                prerequisites[here] |= 1 << (i*n+j-1)
            if i+1 < n and j:
                prerequisites[here] |= 1 << ((i+1)*n+j-1)

        @lru_cache(None)
        def count(done):
            if done == (1 << (n*n))-1:
                return 1
            return sum(count(done | (1 << v)) for v, mask in enumerate(prerequisites)
                       if not (done >> v & 1) and mask & done == mask)

        exact = count(0)
        levels = Counter(i+2*j for i, j in product(range(n), repeat=2))
        lower = prod(factorial(v) for v in levels.values())
        assert exact >= lower
        extensions[n] = dict(exact=exact, level_product_lower=lower)
    return dict(exhaustive_integer_growth_chains=growth_chains,
                exhaustive_lex_growth_chains=lex_chains, minimum_integer_span_n3=minimum,
                complete_pair_sign_checks=pair_checks, exact_local_dag_extensions=extensions,
                author_self_review=True)
def loh_sample_matrix(h, rng):
    """One uniform heap of height h via exponential clocks (T_v = T_parent +
    Exp(subtree size)); returns the (h+1)x(h+1) height-to-target-height
    transport matrix."""
    n = 2 ** (h + 1) - 1
    T = [0.0] * n
    for v in range(n):
        d = (v + 1).bit_length() - 1
        T[v] = (T[(v - 1) // 2] if v else 0.0) + rng.expovariate(2 ** (h - d + 1) - 1)
    order = sorted(range(n), key=T.__getitem__)
    q = h + 1
    A = [[0] * q for _ in range(q)]
    for rank, v in enumerate(order, 1):
        A[h - ((v + 1).bit_length() - 1)][h - (rank.bit_length() - 1)] += 1
    return A


def loh_exact_swaps_sparse(A, budget=20.0):
    """Exact minimum swaps for a many-color balanced matrix: cancel reciprocal
    pairs (excess-preserving), then maximum cycle packing on the residual by
    recursion over simple cycles through the first positive edge, memoized.
    Returns (S, certified); certified is False if the time budget ran out."""
    import time
    from functools import lru_cache
    q = len(A)
    R = [[A[i][j] if i != j else 0 for j in range(q)] for i in range(q)]
    cancelled = 0
    for i in range(q):
        for j in range(i + 1, q):
            m = min(R[i][j], R[j][i])
            R[i][j] -= m
            R[j][i] -= m
            cancelled += m
    flat = tuple(R[i][j] for i in range(q) for j in range(q))
    deadline = time.time() + budget

    class Timeout(Exception):
        pass

    @lru_cache(None)
    def cmax(rem):
        if time.time() > deadline:
            raise Timeout
        if not any(rem):
            return 0
        e = next(i for i, x in enumerate(rem) if x)
        a, b = divmod(e, q)
        best = -1
        stack = [(b, (a, b), (e,))]
        while stack:
            v, seen, edges = stack.pop()
            if rem[v * q + a]:
                r = list(rem)
                for x in edges + (v * q + a,):
                    r[x] -= 1
                best = max(best, 1 + cmax(tuple(r)))
            for u in range(q):
                if u not in seen and rem[v * q + u]:
                    stack.append((u, seen + (u,), edges + (v * q + u,)))
        assert best >= 0
        return best
    try:
        c = cmax(flat)
    except Timeout:
        return None, False
    return cancelled + sum(flat) - c, True


def loh_planner_gap_example(h=12, seed=9012, index=134):
    """A uniform heap of height 12 on which the Section 6 planner is NOT optimal:
    R = 1430 against S = 1429 (D = 1425). Found as sample 134 of the seeded
    stream in the overnight run after pass 13; the planner is exactly optimal
    through height 5 but not in general."""
    import random
    rng = random.Random(seed)
    for _ in range(index):
        loh_sample_matrix(h, rng)
    A = loh_sample_matrix(h, rng)
    S, ok = loh_exact_swaps_sparse(A)
    assert ok
    R = loh_greedy_swaps(A)
    assert (S, R, _loh_D(A)) == (1429, 1430, 1425), (S, R, _loh_D(A))
    return {'S': S, 'R': R, 'D': _loh_D(A), 'B': _loh_B(A)}


def loh_exact_finite_classes(H):
    """Exact E[S_H], E[D_H], E[R_H], E[B(A_H)] by a DP over isomorphism classes
    of rooted ideals (canonical nested pairs), two-phase: forward with the early
    profile history to size 2^(H-1)-1, then a backward DP for the law of the
    size-(2^H - 1) profile given the mid class. Reproduces loh_exact_finite for
    H <= 4; H = 5 takes about two minutes and gives 33,838 histories."""
    import sys
    sys.setrecursionlimit(10000)
    n = 2 ** (H + 1) - 1
    classes = [None]
    index = {}

    def intern(a, b):
        if a > b:
            a, b = b, a
        if (a, b) not in index:
            classes.append((a, b))
            index[(a, b)] = len(classes) - 1
        return index[(a, b)]
    ROOT = intern(0, 0)
    prof = {0: ()}

    def profile(c):
        if c not in prof:
            a, b = classes[c]
            pa, pb = profile(a), profile(b)
            L = max(len(pa), len(pb))
            p = (1,) + tuple((pa[i] if i < len(pa) else 0) + (pb[i] if i < len(pb) else 0) for i in range(L))
            prof[c] = p + (0,) * (H + 1 - len(p))
        return prof[c]
    trans = {}

    def transitions(c, d):
        if (c, d) not in trans:
            out = {}
            if d < H:
                a, b = classes[c]
                w = 2 ** (H - d) - 1
                for side, other in ((a, b), (b, a)):
                    if side == 0:
                        nc = intern(ROOT, other)
                        out[nc] = out.get(nc, 0) + w
                    else:
                        for sub, ww in transitions(side, d + 1):
                            nc = intern(sub, other)
                            out[nc] = out.get(nc, 0) + ww
            trans[(c, d)] = list(out.items())
        return trans[(c, d)]
    mid, last = 2 ** (H - 1) - 1, 2 ** H - 1
    early = {2 ** (t + 1) - 1 for t in range(1, H - 2)}
    states = {(ROOT, ()): 1}
    for j in range(1, mid):
        nxt = {}
        for (c, hist), w in states.items():
            for nc, ww in transitions(c, 0):
                key = (nc, hist + ((profile(nc),) if (j + 1) in early else ()))
                nxt[key] = nxt.get(key, 0) + w * ww
        states = nxt
    by_size = {mid: {c for (c, _) in states}}
    for s in range(mid, last):
        by_size[s + 1] = {nc for c in by_size[s] for nc, _ in transitions(c, 0)}
    F = {c: {profile(c): 1} for c in by_size[last]}
    for s in range(last - 1, mid - 1, -1):
        G = {}
        for c in by_size[s]:
            acc = {}
            for nc, w in transitions(c, 0):
                for p, m in F[nc].items():
                    acc[p] = acc.get(p, 0) + w * m
            G[c] = acc
        F = G
    denom = 1
    for j in range(1, last):
        denom *= (n - j)
    q = H + 1
    full = tuple(2 ** d for d in range(q))
    tot = {'S': 0, 'D': 0, 'R': 0, 'B': 0}
    total = 0
    cache = {}
    for (c, hist), w in states.items():
        for p_last, m in F[c].items():
            key = ((1,) + (0,) * H,) + hist + (profile(c), p_last)
            if key not in cache:
                A = [[0] * q for _ in range(q)]
                prev = (0,) * q
                for t, p in enumerate(key + (full,)):
                    for d in range(q):
                        A[H - d][H - t] += p[d] - prev[d]
                    prev = p
                cache[key] = (loh_exact_swaps(A), _loh_D(A), loh_greedy_swaps(A), _loh_B(A))
            ww = w * m
            total += ww
            for k, v in zip('SDRB', cache[key]):
                tot[k] += ww * v
    assert total == denom
    out = {k: Fraction(v, denom) for k, v in tot.items()}
    out['histories'] = len(cache)
    return out


def block_certificate_checks():
    """S5 self-review: enumerate bucket permutations without the DAG/formula."""
    from itertools import permutations, product
    from xy.sumset_block_certificates import diagonal_extensions, local_certificate, tile_height_bound
    checks, samples = 0, []
    for n in range(1, 5):
        cuts = [[0]+[i for i in range(1, n) if mask >> (i-1) & 1]+[n]
                for mask in range(1 << (n-1))]
        for rows, cols in product(cuts, repeat=2):
            row = [next(k for k in range(len(rows)-1) if rows[k] <= i < rows[k+1]) for i in range(n)]
            col = [next(k for k in range(len(cols)-1) if cols[k] <= j < cols[k+1]) for j in range(n)]
            ways = 1
            for d in range(2*n-1):
                entries = [(i, d-i) for i in range(n) if 0 <= d-i < n]
                valid = 0
                for order in permutations(entries):
                    last, good = {}, True
                    for i, j in order:
                        tile = row[i], col[j]
                        if tile in last and last[tile] > j:
                            good = False
                            break
                        last[tile] = j
                    valid += good
                ways *= valid
            claimed, _ = diagonal_extensions(n, rows, cols)
            assert claimed == ways
            checks += 1
            if rows == cols == list(range(n+1)) or rows == cols == [0, n]:
                samples.append(dict(n=n, rows=rows, enumerated=ways))
    # Full direct relations are specified separately from adjacent grid
    # edges and tile chains. Their transitive closures must agree.
    dense_checks = 0
    for n in (2, 3, 4):
        for split in range(1, n):
            rows, cols = [0, split, n], [0, n-split, n]
            for x, y in (([n*i for i in range(n)], [(n+1)*j for j in range(n)]),
                         ([i*i for i in range(n)], [j*j+j for j in range(n)]),
                         ([0]*n, [0]*n)):
                points = list(product(range(n), repeat=2))
                keys = [(x[i]+y[j], i, j) for i, j in points]
                labels = [(int(i >= split), int(j >= n-split)) for i, j in points]
                direct = [0]*(n*n)
                for v, (i, j) in enumerate(points):
                    for u, (a, b) in enumerate(points):
                        if u != v and ((a <= i and b <= j) or
                                       (labels[u] == labels[v] and keys[u] < keys[v])):
                            direct[v] |= 1 << u
                sparse = [0]*(n*n)
                for u, v in local_certificate(x, y, rows, cols):
                    sparse[v] |= 1 << u
                for matrix in (direct, sparse):
                    for k in range(n*n):
                        for v in range(n*n):
                            if matrix[v] >> k & 1:
                                matrix[v] |= matrix[k]
                assert direct == sparse
                lengths = [1]*(n*n)
                for v in sorted(range(n*n), key=keys.__getitem__):
                    lengths[v] = 1+max((lengths[u] for u in range(n*n) if direct[v] >> u & 1), default=0)
                assert max(lengths) <= tile_height_bound(n, rows, cols)
                dense_checks += 1
    return dict(bucket_permutation_enumerations=checks, dense_relation_checks=dense_checks,
                exact_samples=samples, author_self_review=True)
def loh_special_cycle_excess(A, node_budget=200000):
    """Reviewer proposal P1: the excess S - D equals the minimum over systems of
    simple cycles covering the bad units (long downward edges after reciprocal
    cancellation) of sum(upward edges - 1). Exhaustive search; None if the node
    budget is exhausted."""
    q = len(A)
    res = [[max(0, A[a][b] - A[b][a]) if a != b else 0 for b in range(q)] for a in range(q)]
    bad = {}
    for i in range(q):
        for j in range(i + 2, q):
            if res[j][i]:
                bad[(j, i)] = res[j][i]
                res[j][i] = 0
    if not bad:
        return 0
    INF = 10 ** 9
    best = [INF]
    nodes = [0]

    def climbs(v, t, used):
        if v == t:
            return [(0, [])]
        out = []

        def dfs(u, ups, edges, seen):
            if len(edges) > 2 * q:
                return
            if u == t:
                out.append((ups, list(edges)))
                return
            nxt = [(w, 1) for w in range(u + 1, q)] + ([(u - 1, 0)] if u > 0 else [])
            for w, k in nxt:
                if res[u][w] and w not in seen and (w == t or w not in used):
                    res[u][w] -= 1
                    edges.append((u, w))
                    seen.add(w)
                    dfs(w, ups + k, edges, seen)
                    seen.discard(w)
                    edges.pop()
                    res[u][w] += 1
        dfs(v, 0, [], set())
        return out

    def apply(edges, sign):
        for a, b in edges:
            res[a][b] -= sign

    def rec(remaining, cur, start, used, ups, acc):
        nodes[0] += 1
        if nodes[0] > node_budget:
            raise TimeoutError
        if acc >= best[0]:
            return
        if cur is None:
            if not any(remaining.values()):
                best[0] = acc
                return
            for (j, i), c in remaining.items():
                if c:
                    remaining[(j, i)] -= 1
                    rec(remaining, i, j, {j, i}, 0, acc)
                    remaining[(j, i)] += 1
            return
        for u, edges in climbs(cur, start, used - {start}):
            apply(edges, +1)
            rec(remaining, None, None, set(), 0, acc + ups + u - 1)
            apply(edges, -1)
        for (j2, i2), c in list(remaining.items()):
            if c and (j2 == cur or j2 not in used) and (i2 == start or i2 not in used):
                for u, edges in climbs(cur, j2, used):
                    apply(edges, +1)
                    remaining[(j2, i2)] -= 1
                    rec(remaining, i2, start, used | {j2, i2} | {b for _, b in edges}, ups + u, acc)
                    remaining[(j2, i2)] += 1
                    apply(edges, -1)
    try:
        rec(dict(bad), None, None, set(), 0, 0)
    except TimeoutError:
        return None
    return best[0]


def loh_excess_characterization_check(h=8, samples=300, seed=4250):
    """P1 against the exact optimizer on sampled heaps: every finished search
    must agree with S - D."""
    import random
    rng = random.Random(seed)
    agree = skipped = 0
    for _ in range(samples):
        A = loh_sample_matrix(h, rng)
        S, ok = loh_exact_swaps_sparse(A)
        E2 = loh_special_cycle_excess(A)
        if not ok or E2 is None:
            skipped += 1
            continue
        assert E2 == S - _loh_D(A), (A, S, E2)
        agree += 1
    return {'agree': agree, 'skipped': skipped}


def gap_aggregation_checks():
    """S6 self-review: direct pair enumeration and bitset matrix products."""
    from itertools import product
    from xy.sumset_gap_aggregation import precedence_counts, rank_via_gaps, matrix_words

    def pairs(word, n):
        out = [[0]*n for _ in range(n)]
        for a in range(len(word)):
            for b in range(a+1, len(word)):
                if word[a][0] == 1 and word[b][0] == 0:
                    out[word[b][1]][word[a][1]] += 1
        return out

    def words(prefix, remaining):
        if not any(remaining):
            yield prefix
            return
        for letter, count in enumerate(remaining):
            if count:
                rest = list(remaining)
                rest[letter] -= 1
                yield from words(prefix+[(letter//2, letter % 2)], rest)

    total = 0
    for word in words([], [2, 2, 2, 2]):
        expected = pairs(word, 2)
        assert precedence_counts(word, 2)[0] == expected
        assert precedence_counts(word, 2, sparse=True)[0] == expected
        total += 1
    assert total == 2520
    rng = random.Random(1861)
    ranks_checked = 0
    for n in range(1, 6):
        cases = [([0]*n, [0]*n)]
        cases += [([Fraction(rng.randrange(-3, 4), 7) for _ in range(n)],
                   [Fraction(rng.randrange(-3, 4), 3) for _ in range(n)]) for _ in range(20)]
        for x, y in cases:
            expected = [[sum((x[k]+y[l], k, l) < (x[i]+y[j], i, j)
                             for k, l in product(range(n), repeat=2))
                         for j in range(n)] for i in range(n)]
            actual, work = rank_via_gaps(x, y, sparse=True)
            assert actual == expected
            assert work['scalar_additions'] >= n*n*(n-1)//2
            ranks_checked += 1
    matrices = [[list(bits[:2]), list(bits[2:])] for bits in product((0, 1), repeat=4)]
    products_checked = 0
    for a, b in product(matrices, repeat=2):
        plus, minus = matrix_words(a, b)
        cp, cm = pairs(plus, 2), pairs(minus, 2)
        row_bits = [sum(value << k for k, value in enumerate(row)) for row in a]
        col_bits = [sum(b[k][j] << k for k in range(2)) for j in range(2)]
        expected = [[(left & right).bit_count() for right in col_bits] for left in row_bits]
        assert [[cp[i][j]-cm[i][j] for j in range(2)] for i in range(2)] == expected
        products_checked += 1
    return dict(all_balanced_two_color_words=total, direct_rank_tables=ranks_checked,
                exhaustive_binary_bitset_products=products_checked, author_self_review=True)


def xy_gap_word_checks(seed=20261105):
    """Pass 15: independent check of xy Sections 6-9 (gap-order rank aggregation).

    Own word construction (sorted() on lexicographic keys), brute-force decorated
    ranks with ties, an O(N log N) decoder that makes no real-number comparison
    after the word is known (position lookup plus mergesort, after sorting each
    axis), the two-word binary-product identity with an independent pair count,
    the closed forms behind the note's n = 128 sparse-addition table, and the
    n = 2 realizability count (16 permutation-valued word tables, 8 realizable).
    """
    from fractions import Fraction
    from itertools import permutations, product as iproduct
    rng = random.Random(seed)

    def word(x, y):
        n = len(x)
        ev = [((x[i]-x[k], i-k, 0), 0, i, k) for i in range(n) for k in range(n)]
        ev += [((y[l]-y[j], 0, l-j), 1, j, l) for j in range(n) for l in range(n)]
        ev.sort(key=lambda e: (e[0], e[1]))
        return ev

    def ranks_direct(x, y):
        n = len(x)
        keys = {(i, j): (x[i]+y[j], i, j) for i in range(n) for j in range(n)}
        return [[sum(1 for kl in keys if keys[kl] < keys[(i, j)]) for j in range(n)] for i in range(n)]

    def ranks_from_word(ev, n):
        blue = [0]*n
        out = [[0]*n for _ in range(n)]
        for _, kind, c, _ in ev:
            if kind:
                blue[c] += 1
            else:
                for j in range(n):
                    out[c][j] += blue[j]
        return out

    def oracle_sort(ev, x, y):
        n = len(x)
        kx = sorted(range(n), key=lambda k: (x[k], k), reverse=True)
        ly = sorted(range(n), key=lambda l: (y[l], l))
        posr = [[0]*n for _ in range(n)]
        posb = [[0]*n for _ in range(n)]
        cr, cb = [0]*n, [0]*n
        for p, (_, kind, c, _) in enumerate(ev):
            if kind == 0:
                posr[c][kx[cr[c]]] = p
                cr[c] += 1
            else:
                posb[c][ly[cb[c]]] = p
                cb[c] += 1
        count = [0]

        def less(a, b):
            count[0] += 1
            (i, j), (k, l) = a, b
            return posb[j][l] > posr[i][k]

        def msort(a):
            if len(a) <= 1:
                return a
            m = len(a)//2
            left, right = msort(a[:m]), msort(a[m:])
            out, i, j = [], 0, 0
            while i < len(left) and j < len(right):
                if less(right[j], left[i]):
                    out.append(right[j]); j += 1
                else:
                    out.append(left[i]); i += 1
            return out + left[i:] + right[j:]
        return msort([(i, j) for i in range(n) for j in range(n)]), count[0]

    cases = 0
    for n in range(1, 7):
        for _ in range(40):
            pool = [Fraction(rng.randrange(-4, 5), rng.choice([1, 2, 3])) for _ in range(3)]
            x = [rng.choice(pool) for _ in range(n)]
            y = [rng.choice(pool) for _ in range(n)]
            ev = word(x, y)
            assert ranks_from_word(ev, n) == ranks_direct(x, y)
            order, c = oracle_sort(ev, x, y)
            assert order == sorted(((i, j) for i in range(n) for j in range(n)),
                                   key=lambda p: (x[p[0]]+y[p[1]], p[0], p[1]))
            assert c <= n*n*max(1, (n*n).bit_length())
            cases += 1

    def count(w, n):
        out = [[0]*n for _ in range(n)]
        for a in range(len(w)):
            if w[a][0] == 1:
                for b in range(a+1, len(w)):
                    if w[b][0] == 0:
                        out[w[b][1]][w[a][1]] += 1
        return out

    products = 0
    for n in (1, 2, 3, 4, 5):
        for _ in range(40):
            P = [[rng.randrange(2) for _ in range(n)] for _ in range(n)]
            Q = [[rng.randrange(2) for _ in range(n)] for _ in range(n)]
            plus, minus = [], []
            for k in range(n):
                red = [(0, i) for i in range(n) if P[i][k]]
                blue = [(1, j) for j in range(n) if Q[k][j]]
                plus += blue + red
                minus += red + blue
            pre = [(0, i) for i in range(n) for _ in range(n - sum(P[i]))]
            suf = [(1, j) for j in range(n) for _ in range(n - sum(Q[k][j] for k in range(n)))]
            cp, cm = count(pre + plus + suf, n), count(pre + minus + suf, n)
            assert [[cp[i][j]-cm[i][j] for j in range(n)] for i in range(n)] == \
                [[sum(P[i][k]*Q[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
            products += 1

    n = 128
    assert n*(n-1) + n*n*(n-1)//2 == 1056640
    assert sum(u*(u-1) for u in range(1, n+1)) + n*n*(n-1)//2 == 1739392

    letters = [(0, 0), (0, 0), (0, 1), (0, 1), (1, 0), (1, 0), (1, 1), (1, 1)]
    perm_tables = set()
    for w in set(permutations(letters)):
        t = count(list(w), 2)
        if sorted(v for r in t for v in r) == [0, 1, 2, 3]:
            perm_tables.add(tuple(tuple(r) for r in t))
    realizable = set()
    for x in iproduct(range(-3, 4), repeat=2):
        for y in iproduct(range(-3, 4), repeat=2):
            realizable.add(tuple(tuple(r) for r in ranks_direct(list(x), list(y))))
    assert len(perm_tables) == 16 and len(realizable) == 8 and realizable < perm_tables
    return {'rank_and_oracle_decoder_cases': cases, 'binary_product_words': products,
            'n2_permutation_tables': len(perm_tables), 'n2_realizable_tables': len(realizable)}


def loh_exp_moment_growth(samples=1500, seed=11):
    """P1 addendum 2 (2026-11-05): is E 2^beta_h bounded in h? Monte Carlo of
    E 2^beta at h = 8 and 10 with my clock sampler, and the per-pair Gaussian
    exponent m + v ln2 / 2 for Z = A[3][1] - A[1][3] (a gap-2 pair), whose sign
    decides whether the Gaussian approximation of E 2^Z grows with the level
    size. Both say "grows": the ratio v/|m| is near 3.6 against the threshold
    2/ln 2 = 2.885. Evidence, not proof; the sign of a Gaussian heuristic at
    tilt ln 2 is not a large-deviation lower bound."""
    import math
    rng = random.Random(seed)
    out = {}
    for h in (8, 10):
        s1 = s2 = e2b = 0.0
        for _ in range(samples):
            A = loh_sample_matrix(h, rng)
            beta = sum(max(A[j][i] - A[i][j], 0) for j in range(h + 1) for i in range(j - 1))
            e2b += 2.0 ** beta
            Z = A[3][1] - A[1][3]
            s1 += Z; s2 += Z * Z
        m = s1 / samples; v = s2 / samples - m * m
        out[h] = {'E_2^beta': round(e2b / samples, 2), 'mean_Z31': round(m, 3), 'var_Z31': round(v, 3),
                  'ratio': round(v / -m, 3), 'gauss_log2_E2Z': round(m + v * math.log(2) / 2, 3)}
    assert out[10]['E_2^beta'] > 3 * out[8]['E_2^beta']
    assert out[8]['ratio'] > 2 / math.log(2) and out[10]['ratio'] > 2 / math.log(2)
    assert out[10]['gauss_log2_E2Z'] > out[8]['gauss_log2_E2Z'] > 0
    return out


def loh_tilt_constants(M=100000, T=0.5, terms=48):
    """Pass 16: independent float recomputation of the two limiting constants in
    repair/notes/repair-exponential-moment.md, r (signed deficit rate of
    A_53 - A_35 under the tilted law Q) and d (relative-entropy rate), from the
    note's definitions only: my own hypoexponential CDFs, my own hazard ODE on a
    uniform grid with exact-exponential steps, my own quantiles of the mixture G.
    The certificate claims r > 0.0002854, d < 0.0001790; a float solve is
    expected to land a few units of 1e-7 inside those bounds, not to certify
    them. The assertion is loose on purpose."""
    import math
    lam = [2**(s+1)-1 for s in range(terms)]
    win = {3: (0.015748, 0.031749, 0.6), 5: (0.064539, 0.133531, 1.5)}
    coef = {}
    for s in range(7):
        row = []
        for l in range(s, terms):
            c = 1.0
            for k in range(s, terms):
                if k != l:
                    c *= lam[k]/(lam[k]-lam[l])
            row.append((c, lam[l]))
        coef[s] = row

    def F(s, t):
        return 1-sum(c*math.exp(-r*t) for c, r in coef[s])

    def Pwin(s, v):
        a, b, _ = win[s]
        return 0.0 if v >= b else math.exp(-lam[s]*max(a-v, 0))-math.exp(-lam[s]*(b-v))

    def Z(s, v):
        return 1+(win[s][2]-1)*Pwin(s, v)

    def hazard(s, t):
        if s not in win:
            return lam[s]
        a, b, rho = win[s]
        return lam[s]*(rho if a <= t < b else 1.0)/Z(s, t)
    dt = T/M
    H = {6: [F(6, i*dt) for i in range(M+1)]}
    for s in range(5, -1, -1):
        y = [0.0]*(M+1)
        for i in range(M):
            b = hazard(s, (i+0.5)*dt)
            P = 0.5*(H[s+1][i]+H[s+1][i+1])
            y[i+1] = P+(y[i]-P)*math.exp(-b*dt)
        H[s] = y
    p = [2.0**-(s+1) for s in range(6)]
    G = [1-math.exp(-i*dt)+sum(p[s]*(H[s][i]-F(s, i*dt)) for s in range(6)) for i in range(M+1)]
    assert all(G[i] < G[i+1] for i in range(M)), 'G must be strictly increasing'

    def quantile(q):
        j = next(j for j in range(1, M+1) if G[j] >= q)
        return ((j-1)+(q-G[j-1])/(G[j]-G[j-1]))*dt
    tq = {k: quantile(2.0**-k) for k in (3, 4, 5, 6)}

    def Hs(s, t):
        x = t/dt
        j = int(x)
        return H[s][j]+(x-j)*(H[s][j+1]-H[s][j])
    r = (Hs(5, tq[3])-Hs(5, tq[4]))/64-(Hs(3, tq[5])-Hs(3, tq[6]))/16

    def kl(s, v):
        rho = win[s][2]
        P = Pwin(s, v)
        z = 1+(rho-1)*P
        return rho*P*math.log(rho)/z-math.log(z)
    d3 = sum(kl(3, (i+0.5)*dt)*(H[4][i+1]-H[4][i]) for i in range(M))/16
    d5 = sum(kl(5, (i+0.5)*dt)*(F(6, (i+1)*dt)-F(6, i*dt)) for i in range(M))/64
    d = d3+d5
    gain = math.log(2)*r-d
    # the certificate's quantile brackets and bounds, reproduced loosely
    for k, (lo, hi) in {3: (0.13509, 0.13512), 4: (0.06612, 0.06615), 5: (0.03251, 0.03254), 6: (0.01578, 0.01581)}.items():
        assert lo-2e-5 < tq[k] < hi+2e-5, (k, tq[k])
    assert 0.0002854 < r < 0.00030 and 0.000175 < d < 0.0001790 and gain > 1.8e-5, (r, d, gain)
    return {'r': round(r, 8), 'd': round(d, 8), 'd3': round(d3, 8), 'd5': round(d5, 8),
            'ln2_r_minus_d': round(gain, 8), 'quantiles': {k: round(v, 6) for k, v in tq.items()}}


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
    loh = loh_transport_matrix()
    assert loh['delta_within_truncation'] and loh['min_long_pair_margin'] > 0 and loh['cut_balance_identity']
    movers = loh_down_movers()
    assert -0.2225 < movers[-1]['increment'] < -0.2205
    fifteen = loh_excess_fifteen()
    assert fifteen['E_excess'] == '2/429'
    sign = loh_sign_proof_checks()
    mono = monotone_gap_structure()
    assert mono['pair_crossing_checks'] > 1000
    unordered = unordered_drift_checks()
    assert loh_dst_tau(2) == Fraction(1, 32) and loh_dst_tau(3) == Fraction(4633925, 33554432)
    # pass 9: localization lemmas, sampler sensitivity, exact small heights, uniform error bounds
    lemmas = loh_localization_lemmas()
    assert lemmas['equality_cases'] > 20
    finite = {h: loh_exact_finite(h) for h in range(1, 5)}
    assert finite[3]['S'] - finite[3]['D'] == Fraction(2, 429) and finite[3]['B'] == Fraction(4, 429)
    assert finite[4]['S'] - finite[4]['D'] == Fraction(39597959, 756197910)
    assert all(finite[h]['R'] == finite[h]['S'] for h in finite)  # greedy optimal in expectation through h=4
    sens = loh_stopped_profile_sensitivity()
    bounds = loh_uniform_error_bounds()
    assert bounds['worst_error_over_bound'] < 0.1 and bounds['worst_reverse_flow_ratio'] < 0.02
    # pass 10: xy drift discovery lemma
    drift = xy_drift_discovery()
    # passes 11 and 12: eta tail estimate; unordered orbit recognition
    eta_tail = loh_eta_tail_estimate()
    assert eta_tail['worst_eta_gap_over_2^-r'] < 0.2
    orbit = xy_unordered_orbit()
    gapword = xy_gap_word_checks()
    # overnight run after pass 13: class DP agrees with the plain DP; planner not optimal in general
    cls4 = loh_exact_finite_classes(4)
    assert all(cls4[k] == finite[4][k] for k in 'SDRB') and cls4['histories'] == 155
    gap = loh_planner_gap_example()
    charac = loh_excess_characterization_check()
    expm = loh_exp_moment_growth()
    tilt = loh_tilt_constants()
    assert charac['agree'] >= 250
    rank_two = rank_two_reduction_checks()
    bounded = bounded_relation_checks()
    transforms = order_transformation_checks()
    transforms['block_certificates'] = block_certificate_checks()
    transforms['gap_aggregation'] = gap_aggregation_checks()
    return {'order_transformations': transforms, 'bounded_relations': bounded, 'rank_two_reduction': rank_two, 'unordered_drift': unordered, 'loh_localization': lemmas, 'loh_exact_finite': {h: {k: str(v) for k, v in d.items()} for h, d in finite.items()},
            'loh_stopped_profiles': sens, 'loh_uniform_error_bounds': bounds, 'xy_drift_discovery': drift, 'loh_eta_tail': eta_tail, 'xy_unordered_orbit': orbit, 'xy_gap_word': gapword, 'loh_planner_gap_example': gap, 'loh_excess_characterization': charac, 'loh_exp_moment_growth': expm, 'loh_tilt_constants': tilt,
            'loh_sign_proof': sign, 'monotone_gap_lemmas': mono, 'loh_dst_tau': {'tau_2': '1/32', 'tau_3': '4633925/33554432'}, 'loh_transport': loh, 'loh_down_movers': movers, 'loh_fifteen': fifteen,
'seven_node': seven, 'q_hook_quotient': hook,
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
