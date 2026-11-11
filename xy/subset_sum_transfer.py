"""Exact checks for the #138 explicit-alias transfer; not a faster sorter.

Integer word-RAM bounds are proved in notes/subset-sum-transfer.md. Python
big-integer costs are not unit-cost measurements. Counters count comparisons,
row queries, emitted incidences, and prefix-count queries, not elapsed time.
"""
import argparse
import itertools
import json
import random
from fractions import Fraction


def lower(a, value, stats, upper=False):
    lo, hi = 0, len(a)
    while lo < hi:
        mid = (lo + hi) // 2
        stats['binary_comparisons'] += 1
        if (a[mid] <= value if upper else a[mid] < value):
            lo = mid + 1
        else:
            hi = mid
    return lo


class AliasIndex:
    def __init__(self, x, y, p):
        if type(p) is not int or p <= 0:
            raise ValueError('positive integer modulus required')
        x, y = list(x), list(y)
        if any(type(v) is not int for v in x + y):
            raise TypeError('integer inputs required; no real-to-integer conversion')
        self.x, self.y, self.p = list(x), list(y), p
        # Sorting comparisons charged in theorem; this counter is query-only.
        records = sorted((v % p, v, j) for j, v in enumerate(y))
        self.residues, self.groups, self.values = [], [], []
        for r, v, j in records:
            if not self.residues or r != self.residues[-1]:
                self.residues.append(r)
                self.groups.append([])
                self.values.append([])
            self.groups[-1].append((v, j))
            self.values[-1].append(v)
        self.stats = dict(binary_comparisons=0, row_queries=0, emitted=0)

    def intervals(self, t):
        if type(t) is not int:
            raise TypeError('integer target required')
        for i, v in enumerate(self.x):
            self.stats['row_queries'] += 1
            r = (t - v) % self.p
            k = lower(self.residues, r, self.stats)
            if k == len(self.residues) or self.residues[k] != r:
                continue
            vals = self.values[k]
            a = lower(vals, t-v, self.stats)
            b = lower(vals, t-v, self.stats, upper=True)
            yield i, self.groups[k], a, b

    def report(self, t):
        for i, group, a, b in self.intervals(t):
            for lo, hi in ((0, a), (b, len(group))):
                for k in range(lo, hi):
                    _, j = group[k]
                    self.stats['emitted'] += 1
                    yield i, j

    def count(self, t):
        return sum(a + len(g) - b for _, g, a, b in self.intervals(t))


def interval_aliases(N, P):
    a, r = divmod(N, P)
    return P*a*(a-1) + 2*a*r


def direct(x, y):
    return sorted((a+b, i, j) for i, a in enumerate(x)
                  for j, b in enumerate(y))


def check_case(x, y, p, targets):
    idx = AliasIndex(x, y, p)
    ordered = direct(x, y)
    for t in targets:
        want = sorted((i, j) for s, i, j in ordered if s != t and (s-t) % p == 0)
        got = sorted(idx.report(t))
        assert got == want, (x, y, p, t, got, want)
        assert idx.count(t) == len(want)
    # Euclidean carries restore exact labelled order, including negatives/ties.
    encoded = []
    for i, a in enumerate(x):
        qa, ra = divmod(a, p)
        for j, b in enumerate(y):
            qb, rb = divmod(b, p)
            carry, rem = divmod(ra+rb, p)
            encoded.append((qa+qb+carry, rem, i, j))
    recovered = [(p*q+r, i, j) for q, r, i, j in sorted(encoded)]
    assert recovered == ordered
    return len(targets)


def verify():
    seed = 13820261110
    rng = random.Random(seed)
    cases = queries = 0
    assert list(AliasIndex([], [], 1).report(0)) == []
    assert AliasIndex([], [], 1).count(0) == 0
    for n in range(1, 4):
        arrays = list(itertools.combinations_with_replacement(range(-2, 3), n))
        for x in arrays:
            for y in arrays:
                for p in range(1, 6):
                    queries += check_case(x, y, p, list(range(-5, 6)))
                    cases += 1
    special = [([0, 0, 0], [0, 0, 0]),
               ([0, 1, 2, 3], [0, 1, 2, 3]),
               ([-10**100, 0, 1, 10**100], [-7, -1, 0, 7]),
               ([6, 7, 8], [-8, -7, -6]),
               ([1, 10**20, 10**60], [2, 10**30, 10**90])]
    for _ in range(200):
        n = rng.randrange(1, 10)
        special.append(([rng.randrange(-50, 51) for _ in range(n)],
                        [rng.randrange(-50, 51) for _ in range(n)]))
    for x, y in special:
        targets = [s for s, _, _ in direct(x, y)] + [-101, 101]
        queries += check_case(x, y, rng.randrange(1, 30), targets)
        cases += 1
    families = []
    for n in (2, 4, 8, 16, 32):
        N = n*n
        x, y = [n*i for i in range(n)], list(range(n))
        for p in sorted(set((1, 2, 3, n, n+1, N-1, N, N+1))):
            idx = AliasIndex(x, y, p)
            actual = sum(sum(1 for _ in idx.report(t)) for t in range(N))
            assert actual == interval_aliases(N, p)
            assert actual*p >= N*N-N*p
            assert idx.stats['emitted'] == actual
            assert idx.stats['row_queries'] == n*N
            families.append(dict(n=n, P=p, aliases=actual,
                                 row_queries=idx.stats['row_queries'],
                                 binary_comparisons=idx.stats['binary_comparisons']))
    # Independently count residue-bucket incidences on isolated source-style weights.
    isolated = 0
    for k in range(1, 6):
        m, n = 2*k, 2**k
        N0 = 1
        while N0 < 12*m:
            N0 *= 2
        C = 1 + m*N0
        weights = [C*(2**h) + rng.randrange(1, N0+1) for h in range(m)]
        def sums(ws):
            out = [0]
            for w in ws:
                out += [s+w for s in out]
            return out
        x, y = sums(weights[:k]), sums(weights[k:])
        ss = [s for s, _, _ in direct(x, y)]
        assert len(set(ss)) == n*n
        L = (12943*m)//25000
        for p in (2**L, 2**(L+1)-1):
            hist = {}
            for s in ss:
                hist[s % p] = hist.get(s % p, 0) + 1
            A = sum(v*(v-1) for v in hist.values())
            assert A*p >= len(ss)**2-len(ss)*p
            idx = AliasIndex(x, y, p)
            assert sum(idx.count(t) for t in ss) == A
            isolated += 1
    rational_rejections = 0
    for x in ([Fraction(1, 10**100), 1], [Fraction(-1, 3), Fraction(2, 3)]):
        try:
            AliasIndex(x, [0, 1], 7)
        except TypeError:
            rational_rejections += 1
        else:
            raise AssertionError('silently accepted noninteger input')
    # Minimal positive-modulus wrap witness; original inputs remain distinguishable.
    assert 3 < 9 and 3 % 7 > 9 % 7
    return dict(status='exact finite checks; proofs are in the note', seed=seed,
                alias_and_carry_cases=cases, target_queries=queries,
                isolated_source_style_cases=isolated,
                noninteger_rejections=rational_rejections,
                family_operation_counts=families)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', required=True)
    parser.parse_args()
    print(json.dumps(verify(), indent=2))
