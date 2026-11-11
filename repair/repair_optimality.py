"""Exact finite-height optimality check by a weighted level-transport DP.

Uses the uniform-heap frontier law, not sampling. The last rank block is
filled deterministically once the first 2**h-1 ranks have been assigned.
Run --verify for heights 1..5. Progress goes to stderr; JSON goes to stdout.
"""
from pathlib import Path
import argparse
from fractions import Fraction
from functools import lru_cache
import json
import sys
from repair.linear_repair import plan_cost, downward, repair
from repair.arbitrary_swaps import witness_heap, is_heap


@lru_cache(maxsize=200000)
def cycle_count(q, flat):
    if not any(flat):
        return 0
    # Reciprocal pairs can be split off in an optimal decomposition.
    rem = list(flat)
    pairs = 0
    for i in range(q):
        for j in range(i+1, q):
            a = min(rem[i*q+j], rem[j*q+i])
            pairs += a
            rem[i*q+j] -= a
            rem[j*q+i] -= a
    if pairs:
        return pairs+cycle_count(q, tuple(rem))
    edge = next(i for i, x in enumerate(flat) if x)
    a, b = divmod(edge, q)
    best = -1
    bound = sum(flat)//3  # after reciprocal cancellation all cycles have length >=3

    def visit(v, seen, edges):
        nonlocal best
        if best == bound:
            return
        if flat[v*q+a]:
            next_rem = list(flat)
            for e in edges+(v*q+a,):
                next_rem[e] -= 1
            best = max(best, 1+cycle_count(q, tuple(next_rem)))
        for u in range(q):
            if u not in seen and flat[v*q+u]:
                visit(u, seen | {u}, edges+(v*q+u,))
    visit(b, {a,b}, (edge,))
    assert best >= 0
    return best


def optimum(A):
    # Root color is always a fixed loop for a heap, but retaining it is harmless.
    q = len(A)
    flat = tuple(0 if i==j else A[i][j] for i in range(q) for j in range(q))
    return sum(flat)-cycle_count(q, flat)


def word_for_matrix(A):
    """Construct a feasible depth word: assign each target block shallow-first."""
    q = len(A)
    word = []
    for target in reversed(range(q)):
        for current in reversed(range(q)):
            word.extend([q-1-current]*A[current][target])
    return word


def exact(h):
    q, n = h+1, 2**(h+1)-1
    last = 2**h-1
    rates = [2**(h-d+1)-1 for d in range(q)]
    # Column-major current-depth/target-depth matrix, first h columns only.
    initial = bytearray(q*h)
    initial[0] = 1
    states = {bytes(initial): 1}
    denominator = 1
    peak = 1
    for rank in range(2, last+1):
        target = rank.bit_length()-1
        nxt = {}
        for flat, weight in states.items():
            counts = [sum(flat[d::q]) for d in range(q)]
            for depth in range(1,q):
                available = 2*counts[depth-1]-counts[depth]
                if available:
                    new = bytearray(flat)
                    new[target*q+depth] += 1
                    key = bytes(new)
                    nxt[key] = nxt.get(key,0)+weight*available*rates[depth]
        states = nxt
        denominator *= n-rank+1
        assert sum(states.values()) == denominator
        peak = max(peak,len(states))
        if rank in (3,7,15,31):
            print(f'h={h} rank={rank}: {len(states)} states',file=sys.stderr,flush=True)
    totals = dict.fromkeys(('S','D','R'),0)
    gaps = {}
    witness = None
    for index,(flat,weight) in enumerate(states.items()):
        A = [[0]*q for _ in range(q)]
        counts = [sum(flat[d::q]) for d in range(q)]
        for depth in range(q):
            for target in range(h):
                A[h-depth][h-target] = flat[target*q+depth]
            A[h-depth][0] = 2**depth-counts[depth]
        S,D,R = optimum(A),downward(A),plan_cost(A)
        assert D <= S <= R
        for name,value in [('S',S),('D',D),('R',R)]:
            totals[name] += weight*value
        gaps[R-S] = gaps.get(R-S,0)+weight
        if R>S and witness is None:
            word = word_for_matrix(A)
            heap = witness_heap(word)
            repaired,swaps,actual = repair(heap)
            assert is_heap(heap) and actual==A and len(swaps)==R
            witness = {'heap':heap,'matrix':A,'S':S,'R':R,'gap':R-S}
        if index and index%5000==0:
            print(f'h={h} optimized {index}/{len(states)}',file=sys.stderr,flush=True)
    means = {name:Fraction(value,denominator) for name,value in totals.items()}
    return {'height':h,'n':n,'transport_matrices':len(states),'peak_states':peak,
            'E_S':str(means['S']),'E_D':str(means['D']),'E_R':str(means['R']),
            'E_R_minus_S':str(means['R']-means['S']),
            'gap_distribution':{str(k):str(Fraction(v,denominator)) for k,v in sorted(gaps.items())},
            'counterexample':witness}


def verify():
    rows = [exact(h) for h in range(1,6)]
    from review_checks import loh_exact_finite, loh_exact_swaps
    for row in rows[:4]:
        independent = loh_exact_finite(row['height'])
        for name in ('S','D','R'):
            assert Fraction(row['E_'+name]) == independent[name]
    # Independently re-optimize any concrete counterexample.
    for row in rows:
        if row['counterexample']:
            w = row['counterexample']
            assert loh_exact_swaps(w['matrix']) == w['S']
    recorded = json.load(open(Path(__file__).parent/'results/arbitrary-swaps.json'))['exact_distributions']
    assert Fraction(rows[-1]['E_S']) == Fraction(next(r['E_S'] for r in recorded if r['height']==5))
    return {'status':'exact finite data; no asymptotic optimality claim','heights':rows}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify',action='store_true')
    ap.add_argument('--height',type=int,default=5)
    args=ap.parse_args()
    if args.height<1 or args.height>5:
        ap.error('height must be in 1..5')
    print(json.dumps(verify() if args.verify else exact(args.height),indent=2))
