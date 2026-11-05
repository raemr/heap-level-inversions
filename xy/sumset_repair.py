"""End-to-end sampled-threshold sumset sorting and indexed-gap instrumentation.

No sorted-output oracle, known input distribution, or value-floor operation.
Threshold balance is randomized; no quadratic full-sorting claim is made.
"""
import argparse
import json
import random
from itertools import combinations_with_replacement, product


def merge(a, le):
    if len(a) < 2:
        return a[:]
    m = len(a)//2
    left, right = merge(a[:m], le), merge(a[m:], le)
    out, i, j = [], 0, 0
    while i < len(left) and j < len(right):
        if le(left[i], right[j]):
            out.append(left[i]); i += 1
        else:
            out.append(right[j]); j += 1
    return out + left[i:] + right[j:]


def run(x, y, seed=0, ap_catalog=False):
    n = len(x)
    if not n or len(y) != n:
        raise ValueError('equal nonempty axes required')
    c = dict(axis_comparisons=0, threshold_sort_comparisons=0,
             classification_comparisons=0, repair_comparator_calls=0,
             coordinate_deductions=0, gap_queries=0, gap_numeric_comparisons=0,
             gap_cache_hits=0, cross_bucket_cache_hits=0,
             catalog_numeric_comparisons=0, catalog_rank_lookups=0)
    def axis_le(a,b):
        c['axis_comparisons'] += 1
        return a <= b
    x, y = merge(list(x),axis_le), merge(list(y),axis_le)
    ranks = {}
    if ap_catalog and n > 1:
        for axis in (x,y):
            step = axis[1]-axis[0]
            for i in range(1,n):
                c['catalog_numeric_comparisons'] += 1
                if step <= 0 or axis[i]-axis[i-1] != step:
                    raise ValueError('strict arithmetic progressions required')
                c['catalog_numeric_comparisons'] += 1
        values = [(axis[1]-axis[0],k) for k,axis in enumerate((x,y))]
        def cat_le(a,b):
            c['catalog_numeric_comparisons'] += 1
            return a[0] <= b[0]
        items = merge([(step*d,k,d) for step,k in values for d in range(1,n)],cat_le)
        rank, last = -1, None
        for value,k,d in items:
            if last is not None: c['catalog_numeric_comparisons'] += 1
            if last is None or value != last: rank += 1
            ranks[k,d] = rank
            last = value
    rng = random.Random(seed)
    # n independent uniform pair indices, with replacement. Numerical floor
    # on sum values is never used; randrange is an index-sampling primitive.
    sample = [(rng.randrange(n),rng.randrange(n)) for _ in range(n)]
    key = lambda p: (x[p[0]]+y[p[1]],p[0],p[1])
    def threshold_le(a,b):
        c['threshold_sort_comparisons'] += 1
        return key(a) <= key(b)
    thresholds = merge(sample, threshold_le)
    buckets = [[] for _ in range(n+1)]
    previous = [0]*n
    for b,t in enumerate(thresholds):
        j = n-1
        for i in range(n):
            while j >= 0:
                c['classification_comparisons'] += 1
                if key((i,j)) <= key(t): break
                j -= 1
            buckets[b].extend((i,k) for k in range(previous[i],j+1))
            previous[i] = j+1
    for i in range(n):
        buckets[-1].extend((i,j) for j in range(previous[i],n))
    cache = {}
    def compare(p,q,b):
        c['repair_comparator_calls'] += 1
        i,j = p; k,l = q
        if i <= k and j <= l:
            c['coordinate_deductions'] += 1
            return True
        if i >= k and j >= l:
            c['coordinate_deductions'] += 1
            return False
        c['gap_queries'] += 1
        g = (min(i,k),max(i,k),min(j,l),max(j,l))
        if g in cache:
            result, owner = cache[g]
            c['gap_cache_hits'] += 1
            c['cross_bucket_cache_hits'] += owner != b
        else:
            if ap_catalog:
                dx,dy = ranks[0,g[1]-g[0]],ranks[1,g[3]-g[2]]
                c['catalog_rank_lookups'] += 2
            else:
                dx, dy = x[g[1]]-x[g[0]], y[g[3]]-y[g[2]]
                c['gap_numeric_comparisons'] += 2
            result = (dx > dy)-(dx < dy)
            cache[g] = result,b
        return result >= 0 if i < k else result < 0
    ordered = []
    for b,items in enumerate(buckets):
        ordered.extend(merge(items,lambda p,q:compare(p,q,b)))
    loads = [len(b) for b in buckets]
    c.update(sums_materialized=n*n, sampled_thresholds=n,
             bucket_square_sum=sum(b*b for b in loads), max_bucket_size=max(loads),
             distinct_gap_queries=len(cache),
             cache_storage_entries=len(cache))
    c['total_charged_comparisons'] = sum(c[k] for k in (
        'axis_comparisons','threshold_sort_comparisons','classification_comparisons',
        'gap_numeric_comparisons','catalog_numeric_comparisons'))
    return [key(p) for p in ordered], c


def verify():
    checks = 0
    for n in range(1,5):
        axes = list(combinations_with_replacement((-2,0,3),n))
        for x,y in product(axes,repeat=2):
            for seed in (0,7):
                answer,c = run(list(reversed(x)),list(reversed(y)),seed)
                expected = sorted((a+b,i,j) for i,a in enumerate(x) for j,b in enumerate(y))
                assert answer == expected
                assert c['cross_bucket_cache_hits'] == 0
                assert c['gap_cache_hits'] == 0
                checks += 1
    ap_checks = 0
    for n in range(1,9):
        for a,b in product(range(1,5),repeat=2):
            x,y = [a*i for i in range(n)],[b*j for j in range(n)]
            answer,c = run(x,y,3,ap_catalog=True)
            assert answer == sorted((v+w,i,j) for i,v in enumerate(x) for j,w in enumerate(y))
            assert c['gap_numeric_comparisons'] == 0
            ap_checks += 1
    return {'exact_end_to_end_checks': checks,'exact_ap_catalog_checks':ap_checks}


def experiment():
    rng = random.Random(816)
    rows = []
    for n in (16,32,64,128):
        families = {
            'uniform': ([rng.randrange(10**8) for _ in range(n)],
                        [rng.randrange(10**8) for _ in range(n)]),
            'arithmetic': (list(range(n)), [3*i for i in range(n)]),
            'separated': (list(range(n)), [n*j for j in range(n)]),
            'clustered': ([100000*(i%2)+rng.randrange(100) for i in range(n)],
                          [100000*(i%3)+rng.randrange(100) for i in range(n)]),
        }
        for name,(x,y) in families.items():
            answer,c = run(x,y,seed=n)
            sx,sy=sorted(x),sorted(y)
            assert answer == sorted((a+b,i,j) for i,a in enumerate(sx) for j,b in enumerate(sy))
            assert c['gap_cache_hits'] == 0
            rows.append(dict(n=n,family=name,mode='direct_gaps',**c))
            if name in ('arithmetic','separated'):
                second,cc = run(x,y,seed=n,ap_catalog=True)
                assert second == answer
                assert cc['repair_comparator_calls'] == c['repair_comparator_calls']
                rows.append(dict(n=n,family=name,mode='ap_catalog',**cc))
    return {'seed':816,'timings_recorded':False,'rows':rows}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='run the exact checks (also run by default)')
    parser.parse_args()
    print(json.dumps({'verification':verify(),'diagnostics':experiment()},indent=2))
