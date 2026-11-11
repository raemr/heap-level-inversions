"""Exact checks for four concrete transfers from the OpenAI mathematics drop.

This is a research checker, not a new sorter. All operation counters exclude
Python representation overhead. General bounds are proved in the paired note.
"""
import argparse
from fractions import Fraction as F
import itertools
import json
import random


def boolean_weights(z):
    """Multilinear basis weights, binary indices with least significant bit first."""
    out = [F(1)]
    for v in z:
        out = [a*(1-v) for a in out] + [a*v for a in out]
    return out


def threshold_extension(x, y, t, z, w, strict=False):
    """Sorted axes, n=2^len(z)=2^len(w); original labels can be retained separately."""
    assert len(x) == len(y) == 2**len(z) == 2**len(w)
    assert list(x) == sorted(x) and list(y) == sorted(y)
    a, b = boolean_weights(z), boolean_weights(w)
    prefix = [F(0)]
    for v in b:
        prefix.append(prefix[-1]+v)
    total = F(0)
    j = len(y)-1
    probes = 0
    for i, v in enumerate(x):
        while j >= 0:
            probes += 1
            s = v+y[j]
            if s < t if strict else s <= t:
                break
            j -= 1
        total += a[i]*prefix[j+1]
    return total, probes


def decorated_extension(x_records, y_records, target, z, w):
    """Presorted (value, original_label) axes and a strict decorated target."""
    assert x_records == sorted(x_records) and y_records == sorted(y_records)
    n=len(x_records)
    assert len(y_records)==n==2**len(z)==2**len(w)
    a,b=boolean_weights(z),boolean_weights(w)
    prefix=[F(0)]
    for value in b:
        prefix.append(prefix[-1]+value)
    j=n-1
    total=F(0)
    probes=0
    for h,(value,i) in enumerate(x_records):
        while j>=0:
            probes+=1
            yy,jj=y_records[j]
            if (value+yy,i,jj)<target:
                break
            j-=1
        total+=a[h]*prefix[j+1]
    return total,probes


def rank_histogram(x_records, y_records, target):
    """Joint Hamming-weight histogram for the common scalar-erasure experiment."""
    n=len(x_records)
    k=(n-1).bit_length()
    assert n==len(y_records)==2**k
    column_counts=[0]*(k+1)
    for j in range(n):
        column_counts[j.bit_count()]+=1
    histogram=[0]*(2*k+1)
    end=n-1
    for i,(value,label) in enumerate(x_records):
        while end>=0 and (value+y_records[end][0],label,y_records[end][1])>=target:
            column_counts[end.bit_count()]-=1
            end-=1
        for h,c in enumerate(column_counts):
            histogram[i.bit_count()+h]+=c
    return histogram,n*(k+1)


def direct_extension(x, y, t, z, w, strict=False):
    # Independent product formula per index, rather than the recursive weights.
    def weight(i, bits):
        out = F(1)
        for h, v in enumerate(bits):
            out *= v if (i >> h) & 1 else 1-v
        return out
    return sum(weight(i,z)*weight(j,w)
               for i,a in enumerate(x) for j,b in enumerate(y)
               if (a+b<t if strict else a+b<=t))


def rank(a):
    a = [list(map(F, row)) for row in a]
    if not a:
        return 0
    r = 0
    for c in range(len(a[0])):
        pivot = next((i for i in range(r,len(a)) if a[i][c]),None)
        if pivot is None:
            continue
        a[r],a[pivot] = a[pivot],a[r]
        v=a[r][c]
        a[r]=[x/v for x in a[r]]
        for i in range(r+1,len(a)):
            v=a[i][c]
            a[i]=[x-v*y for x,y in zip(a[i],a[r])]
        r+=1
        if r==len(a):
            break
    return r


def verify():
    rng=random.Random(378130107148)
    count=0
    probes_max=0
    for k in range(0,5):
        n=2**k
        for _ in range(50):
            x=sorted(F(rng.randrange(-20,21),rng.randrange(1,8)) for _ in range(n))
            y=sorted(F(rng.randrange(-20,21),rng.randrange(1,8)) for _ in range(n))
            z=[F(rng.randrange(-4,6),3) for _ in range(k)]
            w=[F(rng.randrange(-4,6),3) for _ in range(k)]
            t=rng.choice(x)+rng.choice(y)
            for strict in (False,True):
                got,probes=threshold_extension(x,y,t,z,w,strict)
                assert got==direct_extension(x,y,t,z,w,strict)
                assert probes<=2*n-1
                half=[F(1,2)]*k
                got_half,_=threshold_extension(x,y,t,half,half,strict)
                actual=sum(a+b<t if strict else a+b<=t for a in x for b in y)
                assert got_half*n*n==actual
                probes_max=max(probes_max,probes)
                count+=1
    # Near ties, repeated values and huge magnitude differences stay exact.
    for x,y in (([F(0),F(1,10**100)],[F(0),F(1,10**101)]),
                ([F(-10**100),F(10**100)],[F(-1),F(1)]),
                ([F(0),F(0)],[F(0),F(0)])):
        for t in [a+b for a in x for b in y]:
            z,w=[F(-2,3)],[F(5,2)]
            got,_=threshold_extension(x,y,t,z,w)
            assert got==direct_extension(x,y,t,z,w)
            count+=1
    decorated_cases=0
    hermite_cases=0
    for k in range(4):
        n=2**k
        for _ in range(30):
            x=[F(rng.randrange(-3,4),3) for _ in range(n)]
            y=[F(rng.randrange(-3,4),3) for _ in range(n)]
            xx=sorted((v,i) for i,v in enumerate(x))
            yy=sorted((v,j) for j,v in enumerate(y))
            order=sorted((a+b,i,j) for i,a in enumerate(x) for j,b in enumerate(y))
            half=[F(1,2)]*k
            for rank_expected,target in enumerate(order):
                value,probes=decorated_extension(xx,yy,target,half,half)
                assert value*n*n==rank_expected
                assert probes<=2*n-1
                decorated_cases+=1
                if n<=4:
                    histogram,updates=rank_histogram(xx,yy,target)
                    brute=[0]*(2*k+1)
                    for i,(a,ii) in enumerate(xx):
                        for j,(b,jj) in enumerate(yy):
                            if (a+b,ii,jj)<target:
                                brute[i.bit_count()+j.bit_count()]+=1
                    assert histogram==brute and sum(histogram)==rank_expected
                    assert updates==n*(k+1)
                    T=F(2,3)
                    replacement=[(1-T)/2]*k
                    evaluated,_=decorated_extension(xx,yy,target,replacement,replacement)
                    assert evaluated*n*n==sum(c*(1-T)**d*(1+T)**(2*k-d)
                                              for d,c in enumerate(histogram))
                    hermite_cases+=1
    basis_checks=0
    for k in range(1,6):
        n=2**k
        staircase=[[int(j<=i) for j in range(n)] for i in range(n)]
        assert rank(staircase)==n
        # Coordinate functions are linear combinations of prefix differences.
        for h in range(k):
            coeff=[int((j>>h)&1) for j in range(n)]
            rebuilt=[]
            for j in range(n):
                rebuilt.append(sum(coeff[i]*(staircase[i][j]-(staircase[i-1][j] if i else 0))
                                   for i in range(n)))
            assert rebuilt==coeff
            basis_checks+=1
    degree_cases=0
    for k in range(1,9):
        for R in range(1,5):
            roots=list(range(1,10))
            assigned=[set(rng.sample(roots,rng.randrange(R+1))) for _ in range(k)]
            degree=sum(map(len,assigned))
            nullities=0
            for t in roots:
                diagonal=[]
                for rr in assigned:
                    value=F(1)
                    for r in rr:
                        value*=1-F(t,r)
                    diagonal.append(value)
                nullities+=sum(v==0 for v in diagonal)
            assert nullities==degree<=k*R
            degree_cases+=1
    # Sharp rank-loss example B(T)=diag(1-T,1-T/2).
    for t in (1,2):
        assert rank([[1-F(t),0],[0,1-F(t,2)]])==1
    # Min/max cannot be one fixed linear map: failure of additivity in two dimensions.
    def sort2(v): return tuple(sorted(v))
    a,b=(F(1),F(0)),(F(0),F(1))
    assert sort2(tuple(x+y for x,y in zip(a,b))) != tuple(x+y for x,y in zip(sort2(a),sort2(b)))
    # Even granting scalar prefix computation for free, a dense color table has this volume.
    dense_channels=[dict(n=n,word_length=2*n*n,channel_entries=2*n**3)
                    for n in (2,4,8,16,32,64)]
    capacity_checks=0
    for k in range(1,9):
        n=2**k
        points=[sum(((i>>h)&1)*4**h for h in range(k)) for i in range(n)]
        assert len(set(points))==n
        for h in range(k):
            pairs=[(i,i^(1<<h)) for i in range(n) if not (i>>h)&1]
            assert len(pairs)==n//2
            assert sorted(i for pair in pairs for i in pair)==list(range(n))
            assert all(abs(points[i]-points[j])==4**h for i,j in pairs)
            assert sum((F(2,n) for _ in pairs),F(0))==1
            capacity_checks+=1
        if k<=5:
            assert len({x+y for x in points for y in points})==3**k
    return dict(status='exact finite checks; no improved full sorter',seed=378130107148,
                weighted_extension_cases=count,max_staircase_probes=probes_max,
                decorated_rank_queries=decorated_cases,
                common_erasure_histogram_cases=hermite_cases,
                coordinate_span_checks=basis_checks,
                diagonal_degree_budget_cases=degree_cases,
                tensor_sort_additivity_counterexample=True,
                perfect_pair_capacity_checks=capacity_checks,
                square_MM_chunk_exponent=str((F(9,4)+3)/2),
                dense_prefix_channel_volumes=dense_channels)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify',action='store_true',required=True)
    p.parse_args()
    print(json.dumps(verify(),indent=2))
