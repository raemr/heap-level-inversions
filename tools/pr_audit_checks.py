"""Separate-session PR audit: exact label-order enumeration, no clock races.

Run from the repository root with python3 -m tools.pr_audit_checks --verify.
This checks finite formulas and reports preprocessing allocations. It does not
prove asymptotic claims or certify extrapolated limits.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations, product
import json
from unittest.mock import patch


def label_order_moments(n):
    """Integer DP over ancestor-closed subsets; all linear extensions counted.

    At state mask, append the next smallest label at any available vertex.
    Its newly created inversions are previously labeled deeper vertices.
    No transition probabilities or subtree-size weights are used.
    """
    parents = [0] + [1 << ((v-1)//2) for v in range(1, n)]
    depths = [(v+1).bit_length()-1 for v in range(n)]
    deeper = [sum(1 << w for w in range(n) if depths[w] > depths[v])
              for v in range(n)]
    full = (1 << n)-1

    @cache
    def visit(mask):
        if mask == full:
            return 1, 0, 0
        count = first = second = 0
        free = full ^ mask
        while free:
            bit = free & -free
            free ^= bit
            v = bit.bit_length()-1
            if parents[v] and not mask & parents[v]:
                continue
            c, a, b = visit(mask | bit)
            inc = (mask & deeper[v]).bit_count()
            count += c
            first += a + inc*c
            second += b + 2*inc*a + inc*inc*c
        return count, first, second

    count, first, second = visit(0)
    states = visit.cache_info().currsize
    visit.cache_clear()
    mean = Fraction(first, count)
    return mean, Fraction(second, count)-mean*mean, count, states


def verify():
    from inversions import incomplete_trees as inc
    from inversions.token_variance import exact_variance
    from inversions.heap_level_inversions import moments
    from xy.subset_sum_transfer import AliasIndex

    rows = []
    for n in [*range(1, 17), 19, 23, 31]:
        mean, var, count, states = label_order_moments(n)
        assert inc.complete_mean(n) == mean, n
        if n & (n+1) == 0:
            assert exact_variance(n.bit_length()-1) == (mean, var), n
        if n <= 23:
            reference = moments(n)
            assert Fraction(reference['variance']) == var, n
        rows.append({'n': n, 'heap_count': count, 'mean': str(mean),
                     'variance': str(var), 'ideal_states': states})

    # PR #1: unrestricted ancestor inversions, independently of all heap code.
    hist = Counter()
    for labels in permutations(range(7)):
        total = 0
        for v in range(1, 7):
            u = (v-1)//2
            while True:
                total += labels[u] > labels[v]
                if u == 0:
                    break
                u = (u-1)//2
        hist[total] += 1
    first = Fraction(sum(k*c for k, c in hist.items()), 5040)
    second = Fraction(sum(k*k*c for k, c in hist.items()), 5040)
    assert first == 5 and second-first*first == Fraction(16, 3)

    queries = 0
    axes = list(product((-1, 0, 1), repeat=2))
    for x, y in product(axes, repeat=2):
        for p in range(1, 6):
            index = AliasIndex(x, y, p)
            for t in range(-3, 4):
                want = {(i, j) for i in range(2) for j in range(2)
                        if x[i]+y[j] != t and (x[i]+y[j]-t) % p == 0}
                got = list(index.report(t))
                assert set(got) == want and len(got) == len(want)
                assert index.count(t) == len(want)
                queries += 1

    # Diagnostic, not an assertion that the inefficient implementation persists.
    original = inc.subtree_sizes
    allocations = []
    for n in (255, 1023, 4095):
        calls = []
        def observed(size):
            result = original(size)
            calls.append({'requested_n': size, 'list_length': len(result)})
            return result
        with patch.object(inc, 'subtree_sizes', observed):
            inc.complete_mean(n, exact=False)
        allocations.append({'n': n, 'size_arrays': calls})
    return {'status': 'exact finite checks passed; no asymptotic certification',
            'label_order_moments': rows,
            'classical_seven': {'mean': str(first), 'variance': str(second-first*first)},
            'alias_queries_with_negatives_and_ties': queries,
            'complete_mean_preprocessing': allocations}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', required=True)
    parser.parse_args()
    print(json.dumps(verify(), indent=2))
