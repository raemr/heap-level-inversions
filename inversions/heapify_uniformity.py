"""Exhaustively verify Floyd heap construction has equal-size output fibers."""
import json
from collections import Counter
from itertools import permutations
from math import factorial,prod
from inversions.heap_level_inversions import distribution


def floyd_heapify(values):
    a=list(values);n=len(a)
    for root in range(n//2-1,-1,-1):
        u=root
        while 2*u+1<n:
            child=2*u+1
            if child+1<n and a[child+1]<a[child]:child+=1
            if a[u]<a[child]:break
            a[u],a[child]=a[child],a[u];u=child
    return tuple(a)


def verify():
    rows=[]
    for n in range(1,9):
        fibers=Counter(map(floyd_heapify,permutations(range(n))))
        sizes=[1]*n
        for v in range(n-1,0,-1):sizes[(v-1)//2]+=sizes[v]
        multiplicity=prod(sizes)
        assert set(fibers.values())=={multiplicity}
        assert len(fibers)*multiplicity==factorial(n)
        observed=Counter()
        depth=[(u+1).bit_length()-1 for u in range(n)]
        for heap in fibers:
            assert all(heap[(u-1)//2]<heap[u] for u in range(1,n))
            inv=sum(depth[u]<depth[v] and heap[u]>heap[v]
                    for u in range(n) for v in range(n))
            observed[inv]+=1
        expected,_=distribution(n)
        assert observed==Counter({i:c for i,c in enumerate(expected) if c})
        rows.append({'n':n,'heaps':len(fibers),'preimages_per_heap':multiplicity,
                     'cross_level_distribution_agrees':True})
    return rows


if __name__=='__main__':
    print(json.dumps({'exhaustive_uniformity_checks':verify()},indent=2))
