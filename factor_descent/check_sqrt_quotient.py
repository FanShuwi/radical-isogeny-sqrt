"""Compare normalized square-root Vélu with direct subgroup sums."""

from collections import Counter
from time import perf_counter
from sqrt_quotient import quotient_fast
from curve import Curve


def check(E,V,d):
    kernel = {E.mul(V,j) for j in range(d)}
    b2=E.a1**2+4*E.a2
    b4=E.a1*E.a3+2*E.a4
    reps = {r[0]: r for r in kernel if r}
    t=w=0
    for x,y in reps.values():
        tx=6*x*x+b2*x+b4
        t+=tx
        w+=x*tx+(2*y+E.a1*x+E.a3)**2
    codomain=Curve(E.p,E.a1,E.a2,E.a3,(E.a4-5*t)%E.p,(E.a6-b2*t-7*w)%E.p)
    tests=[None,V,E.neg(V)]
    tests.extend(E.points[1::max(1,len(E.points)//5)])
    for S in tests:
        if S in kernel:
            expected=None
        else:
            x,y=S
            for r in kernel-{None}:
                q=E.add(S,r)
                x+=q[0]-r[0]
                y+=q[1]-r[1]
            expected=x%E.p,y%E.p
        assert quotient_fast(E,S,V,d)==(codomain,expected),(E,V,d,S,expected)
    return len(tests)


def run():
    counts=Counter()
    c3=Curve(3,0,0,0,2,1)
    counts[7]+=check(c3,(0,2),7)
    characteristics={3}
    for p in [3,5,7,11,13,19,31,43,71,131,193]:
        for seed in range(22):
            z=seed%p
            E=Curve(p,(z+1)%p,(z*z+3)%p,(2*z+1)%p,(4*z*z+2)%p,(z**3+1)%p)
            if not E.nonsingular():
                continue
            group_order=len(E.points)
            for d in [3,5,7,9,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,79,83,89,97]:
                if group_order%d or p==d:
                    continue
                for pt in E.points[1:]:
                    V=E.mul(pt,group_order//d)
                    if V is not None and (d!=9 or E.mul(V,3) is not None):
                        break
                else:
                    continue
                counts[d]+=check(E,V,d)
                characteristics.add(p)
    print("Characteristics:",sorted(characteristics))
    print("Orders and number of test points:",sorted(counts.items()))
    print("Total comparisons:",sum(counts.values()))
    assert 3 in characteristics and len(counts)>10


def check_large():
    """Exact agreement with streaming direct Vélu for five larger kernels."""
    for n in (263,1013,4091,16187,64037):
     p=4*n-1
     E=Curve(p,0,0,0,-1%p,0)
     for x in range(2,p):
      y=pow(x**3-x,(p+1)//4,p)
      if (y*y-(x**3-x))%p:continue
      S=x,y
      P=E.mul(S,4)
      if P and E.mul(S,n) is not None:break
     assert E.mul(P,n) is None
     start=perf_counter(); EE,SS=quotient_fast(E,S,P,n); fast=perf_counter()-start
     # Direct normalized sums, evaluated streaming rather than coordinate fitting.
     x,y=S;t=w=0;R=None
     start=perf_counter()
     for j in range(1,n):
      R=E.add(R,P); T=E.add(S,R);x+=T[0]-R[0];y+=T[1]-R[1]
      if j<=n//2:
       ta=6*R[0]**2-2;t+=ta;w+=R[0]*ta+4*R[1]**2
     assert (x%p,y%p)==SS
     assert Curve(p,0,0,0,(-1-5*t)%p,(-7*w)%p)==EE
     print(n,p,round(fast,4),round(perf_counter()-start,4),flush=True)

if __name__=='__main__':
    run()
    check_large()
