"""Keep BFS total inversions, cross-level inversions, and the q-hook quotient distinct."""
import json
from collections import Counter
from fractions import Fraction as F
from itertools import permutations


def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c


def divide(a,b):
    a=a[:]
    q=[0]*(len(a)-len(b)+1)
    for i in range(len(q)-1,-1,-1):
        assert a[i+len(b)-1]%b[-1]==0
        q[i]=a[i+len(b)-1]//b[-1]
        for j,x in enumerate(b): a[i+j]-=q[i]*x
    assert not any(a)
    return q


def moments(poly):
    count=sum(poly)
    mean=F(sum(i*c for i,c in enumerate(poly)),count)
    variance=F(sum(i*i*c for i,c in enumerate(poly)),count)-mean*mean
    return {'degree':len(poly)-1,'coefficients':poly,'count':count,
            'mean':str(mean),'variance':str(variance)}


def verify():
    n=7
    total,cross=Counter(),Counter()
    depths=[(i+1).bit_length()-1 for i in range(n)]
    for a in permutations(range(1,n+1)):
        if any(a[(i-1)//2]>a[i] for i in range(1,n)): continue
        inv=sum(a[i]>a[j] for i in range(n) for j in range(i+1,n))
        within=sum(a[i]>a[j] for i in range(n) for j in range(i+1,n) if depths[i]==depths[j])
        level=sum(a[i]>a[j] for i in range(n) for j in range(n) if depths[i]<depths[j])
        assert inv==within+level
        total[inv]+=1; cross[level]+=1
    numerator=[1]
    for k in range(1,n+1): numerator=mul(numerator,[1]*k)
    hook=divide(numerator,mul([1]*7,mul([1]*3,[1]*3)))
    bfs=[total[i] for i in range(max(total)+1)]
    crosspoly=[cross[i] for i in range(max(cross)+1)]
    assert len(bfs)-1==9 and len(hook)-1==11 and crosspoly==[48,24,8]
    assert sum(bfs)==sum(hook)==sum(crosspoly)==80
    return {'n':n,'subtraction_identity_checked_per_heap':True,
            'bfs_total':moments(bfs),'cross_level':moments(crosspoly),
            'forest_q_hook_quotient':moments(hook),
            'conclusion':'The subtraction identity uses BFS total, not the q-hook statistic.'}


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
