"""Verify full inputs against distinct constructions; time semiprime splitting.
Times compare two settings of THIS implementation, never another repository.
"""
import random
from collections import Counter
from math import prod
from statistics import median
from time import perf_counter
from radical_fast import full_step
from direct_reference import five_sum, split
from curve import Curve
from direct_reference import reference
from power_two_step import full_step as two_step
from frobenius_reference import step_tate

def small():
    counts=Counter()
    for p in (5,7,11,17,19,31,43,53,97,193,433):
        for b in range(1,min(p,16)):
            for c in range(min(p,15)):
                E=Curve(p,(1-c)%p,-b%p,-b%p)
                if not E.nonsingular():
                    continue
                multiples=[]
                Q=(0,0)
                while Q is not None and len(multiples)<64:
                    multiples.append(Q)
                    Q=E.add(Q,(0,0))
                n=len(multiples)+1
                if Q is not None or n<4 or n%p==0:
                    continue
                rad=E.div(-1,b*b*prod(x for x,y in multiples[1:-1]))
                primes=split(n)
                for alpha in range(1,p):
                    if pow(alpha,n,p)!=rad:
                        continue
                    xs=[None]+[x for x,y in multiples[:-1]]
                    change,tate=five_sum(b,c,n,alpha,xs,p)
                    for seq in sorted({tuple(primes),tuple(primes[::-1])}):
                        out=full_step(b,c,p,seq,alpha)
                        assert out['change']==change and out['tate']==tate
                        assert out['point']==reference(E,b,c,alpha,n)
                        assert out['alpha']==alpha
                        counts['orderings']+=1
                    counts['branches']+=1
    print("Direct seven-output comparisons:",dict(counts))

FIXTURES=[
 (41611,6998,10810,101,103,4448,{2:2}),
 (4088467,3775327,2086488,1009,1013,3908882,{2:2}),
 (2804481763,2551529057,2651097433,10007,10009,1364033984,{2:2,7:1}),
 (72002592007127,55998956627916,59144520880087,1000003,1000033,21770194121122,{2:3,3:2})
]

def timed(b,c,p,seq,alpha,reps):
    times=[]
    for _ in range(reps):
        Curve.add.cache_clear()
        start=perf_counter()
        out=full_step(b,c,p,seq,alpha)
        times.append(perf_counter()-start)
    return out,median(times)

def large():
    p,b,c,a=2**31-1,54588705,1342468196,984167975
    for alpha in (a,p-a):
        u=full_step(b,c,p,[2]*30,alpha)
        v=two_step(p,b,c,2**30,alpha)
        for key in ('curve','change','tate','point'):
            assert u[key]==v[key]
    print("2^30 both branches equal the independently implemented quadratic-fibre algorithm.")
    for p,b,c,l,r,alpha,cofactor in FIXTURES:
        N=l*r
        u,tsplit=timed(b,c,p,[l,r],alpha,3)
        v=full_step(b,c,p,[r,l],alpha)
        assert u==v
        t=step_tate(b,c,p,N,cofactor,random.Random(128))
        s,x,y,z=u['change']
        assert (*u['tate'],x,z,s,y,u['alpha'])==t
        direct="not run"
        if N<=2_000_000:
            w,tm=timed(b,c,p,[N],alpha,3)
            assert u==w
            direct=f"{tm:.6f} s"
        print(f"N={l}*{r}={N}  split: {tsplit:.6f} s  one block: {direct}; complement and reversed order agree.",flush=True)

if __name__=='__main__':
    small()
    large()
