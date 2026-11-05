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
    return {'unordered_drift': unordered, 'loh_sign_proof': sign, 'monotone_gap_lemmas': mono, 'loh_dst_tau': {'tau_2': '1/32', 'tau_3': '4633925/33554432'}, 'loh_transport': loh, 'loh_down_movers': movers, 'loh_fifteen': fifteen,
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
