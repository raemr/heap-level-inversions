"""Global sum ranks from a shared gap order; cubic reference aggregation.

Red (i,k) has key (X_i-X_k,i-k,0), color i. Blue (l,j) has key
(Y_l-Y_j,0,l-j), color j. Sort by these exact lexicographic keys, with red
before blue at equality. The number of blue-j events before red-i events
is the rank of (X_i+Y_j,i,j), including all numerical ties. The integer
components implement formal infinitesimals, without choosing an epsilon.

The catalog uses O(n^2 log(n+1)) time here. Dense aggregation performs n^3
scalar additions. Sparse aggregation also has a cubic lower bound on these
words: n(n-1)/2 positive red keys occur after every zero blue event.

For arbitrary balanced colored words, two aggregations recover the ordinary
integer product of binary matrices. This is not a reduction of matrix
multiplication to X+Y: the constructed words need not be realizable gap
orders. The factorization checker exposes a matrix product plus within-chunk
counts; it does not implement fast matrix multiplication.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
import random

from .sumset_repair import merge
from .sumset_quadratic_axis import Q2


def gap_word(x, y):
    """Input indices are retained; neither axis needs to be pre-sorted."""
    n = len(x)
    if n < 1 or len(y) != n:
        raise ValueError('equal nonempty axes required')
    comparisons = 0

    def le(first, second):
        nonlocal comparisons
        comparisons += 1
        return first <= second

    # kind 0 is red, kind 1 blue. Remaining fields only stabilize equal
    # events of the same type; they cannot change a red/blue precedence.
    events = [(x[i]-x[k], i-k, 0, 0, i, k) for i, k in product(range(n), repeat=2)]
    events += [(y[l]-y[j], 0, l-j, 1, j, l) for l, j in product(range(n), repeat=2)]
    ordered = merge(events, le)
    return [(e[3], e[4]) for e in ordered], dict(
        difference_evaluations=2*n*n, event_key_comparisons=comparisons,
        event_count=2*n*n, catalog_construction_included=True)


def precedence_counts(word, colors, sparse=False):
    """Count blue-j-before-red-i pairs; every scalar addition is charged."""
    if colors < 1 or any(kind not in (0, 1) or not 0 <= color < colors for kind, color in word):
        raise ValueError('invalid color or event type')
    blue = [0]*colors
    out = [[0]*colors for _ in range(colors)]
    active, additions, blues, reds = [], 0, 0, 0
    for kind, color in word:
        if kind == 1:
            if not blue[color]:
                active.append(color)
            blue[color] += 1
            blues += 1
        else:
            for j in active if sparse else range(colors):
                out[color][j] += blue[j]
                additions += 1
            reds += 1
    return out, dict(blue_events=blues, red_events=reds,
                     scalar_additions=additions, sparse=sparse)


def rank_via_gaps(x, y, sparse=False):
    word, stats = gap_word(x, y)
    ranks, count_stats = precedence_counts(word, len(x), sparse=sparse)
    return ranks, dict(**stats, **count_stats)


def ordered_pairs_from_ranks(ranks):
    """Linear output scatter after ranks have been computed, with validation."""
    n = len(ranks)
    order = [None]*(n*n)
    for i, row in enumerate(ranks):
        if len(row) != n:
            raise ValueError('square rank matrix required')
        for j, rank in enumerate(row):
            if not isinstance(rank, int) or not 0 <= rank < n*n or order[rank] is not None:
                raise ValueError('ranks must be a permutation of 0,...,n^2-1')
            order[rank] = i, j
    return order


def matrix_words(a, b):
    """Two balanced words whose count-matrix difference is a*b (binary input)."""
    n = len(a)
    if n < 1 or len(b) != n or any(len(row) != n or any(v not in (0, 1) for v in row) for row in a+b):
        raise ValueError('two equally sized nonempty binary square matrices required')
    prefix = [(0, i) for i in range(n) for _ in range(n-sum(a[i]))]
    suffix = [(1, j) for j in range(n) for _ in range(n-sum(b[k][j] for k in range(n)))]
    plus, minus = prefix[:], prefix[:]
    for k in range(n):
        red = [(0, i) for i in range(n) if a[i][k]]
        blue = [(1, j) for j in range(n) if b[k][j]]
        plus.extend(blue+red)
        minus.extend(red+blue)
    plus.extend(suffix)
    minus.extend(suffix)
    assert all(Counter(w) == Counter({(kind, color): n for kind in (0, 1) for color in range(n)})
               for w in (plus, minus))
    return plus, minus


def chunk_factorization(word, colors, size):
    """Return A,B,W with total counts A*B+W; verification storage is explicit.

    A[i,t] is red-i frequency in chunk t. B[t,j] counts blue-j before chunk
    t. W counts pairs inside chunks by direct pair enumeration. This helper
    materializes all factors; the analytic square-product blocking can
    process groups of at most colors chunks to avoid storing them all.
    """
    if size < 1:
        raise ValueError('positive chunk size required')
    chunks = [word[start:start+size] for start in range(0, len(word), size)]
    a = [[0]*len(chunks) for _ in range(colors)]
    b, before = [], [0]*colors
    within = [[0]*colors for _ in range(colors)]
    local_pairs = 0
    for t, chunk in enumerate(chunks):
        b.append(before[:])
        for at, (kind, color) in enumerate(chunk):
            if kind == 0:
                a[color][t] += 1
                for prev_kind, prev_color in chunk[:at]:
                    local_pairs += 1
                    if prev_kind == 1:
                        within[color][prev_color] += 1
            else:
                before[color] += 1
    return a, b, within, dict(chunks=len(chunks), local_pair_checks=local_pairs,
                              factor_entries=2*colors*len(chunks))


def _product(a, b):
    """Ordinary cubic matrix product for verification, not a fast primitive."""
    return [[sum(a[i][k]*b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def verify():
    cases = 0
    for n in range(1, 5):
        axes = list(product((-1, 0, 2), repeat=n))
        for x, y in product(axes, repeat=2):
            ranks, work = rank_via_gaps(x, y)
            expected = [(i, j) for _, i, j in sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))]
            assert ordered_pairs_from_ranks(ranks) == expected
            sparse, sparse_work = rank_via_gaps(x, y, sparse=True)
            assert sparse == ranks
            assert work['scalar_additions'] == n**3
            assert sparse_work['scalar_additions'] >= n*n*(n-1)//2
            cases += 1
    rng = random.Random(1860)
    extra = [([0, 0, 0], [0, 0, 0]),
             ([Fraction(1, 10**100), 1, 10**100], [0, Fraction(1, 10**90), 1]),
             ([0, 1, 3, 9], [0, Q2(0, 1), Q2(0, 3), Q2(0, 9)])]
    extra += [([Q2(rng.randrange(-5, 6), rng.randrange(-5, 6)) for _ in range(5)],
               [Q2(rng.randrange(-5, 6), rng.randrange(-5, 6)) for _ in range(5)]) for _ in range(50)]
    for x, y in extra:
        ranks, _ = rank_via_gaps(x, y)
        expected = [(i, j) for _, i, j in sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))]
        assert ordered_pairs_from_ranks(ranks) == expected
    reductions, factorizations = 0, 0
    nonrealizable = []
    for n in (1, 2, 3, 4, 8):
        if n <= 2:
            mats = [[list(bits[i*n:(i+1)*n]) for i in range(n)] for bits in product((0, 1), repeat=n*n)]
            matrix_pairs = list(product(mats, repeat=2))
        else:
            matrix_pairs = [([[rng.randrange(2) for _ in range(n)] for _ in range(n)],
                             [[rng.randrange(2) for _ in range(n)] for _ in range(n)]) for _ in range(40)]
        for a, b in matrix_pairs:
            plus, minus = matrix_words(a, b)
            cp, _ = precedence_counts(plus, n)
            cm, _ = precedence_counts(minus, n)
            assert [[cp[i][j]-cm[i][j] for j in range(n)] for i in range(n)] == _product(a, b)
            reductions += 1
        for word in matrix_words(*matrix_pairs[-1]):
            direct, _ = precedence_counts(word, n)
            for size in sorted({1, max(1, n//2), n, 2*n*n}):
                a, b, within, _ = chunk_factorization(word, n, size)
                cross = _product(a, b)
                assert [[cross[i][j]+within[i][j] for j in range(n)] for i in range(n)] == direct
                factorizations += 1
        ones = [[1]*n for _ in range(n)]
        plus, minus = matrix_words(ones, ones)
        for word, expected in ((plus, n*(n+1)//2), (minus, n*(n-1)//2)):
            counts, _ = precedence_counts(word, n)
            assert all(value == expected for row in counts for value in row)
        if n > 1:
            nonrealizable.append(dict(n=n, plus_entry=n*(n+1)//2, minus_entry=n*(n-1)//2,
                                      reason='constant tables cannot be permutations of sum ranks'))
    rows = []
    for n in (8, 16, 32, 64, 128):
        families = {'progression': (list(range(n)), list(range(n))),
                    'all_ties': ([0]*n, [0]*n),
                    'irregular': ([rng.randrange(-n*n, n*n) for _ in range(n)],
                                  [rng.randrange(-n*n, n*n) for _ in range(n)])}
        for name, (x, y) in families.items():
            ranks, work = rank_via_gaps(x, y, sparse=True)
            expected = [(i, j) for _, i, j in sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))]
            assert ordered_pairs_from_ranks(ranks) == expected
            assert work['scalar_additions'] >= n*n*(n-1)//2
            rows.append(dict(n=n, family=name, **work, dense_additions=n**3,
                             sparse_additions_lower=n*n*(n-1)//2))
    return dict(exhaustive_tie_and_unsorted_rank_cases=cases, additional_exact_rank_cases=len(extra),
                binary_product_reduction_cases=reductions, factorization_cases=factorizations,
                explicit_nonrealizable_word_pairs=nonrealizable,
                diagnostics=rows, general_quadratic_sort_found=False,
                generic_words_proved_realizable_as_gap_orders=False,
                fast_matrix_multiplication_implemented=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.parse_args()
    print(json.dumps(dict(verification=verify()), indent=2))
