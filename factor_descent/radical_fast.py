"""Compute a complete selected radical step over a prime field p >= 5.
Supply Tate parameters (b,c), the factors of N, and the chosen Decru alpha=-beta.
Use 2 and odd factors; odd composite blocks are allowed for comparison.
"""
import argparse
from functools import lru_cache
from math import gcd, prod
from fast_weighted import subgroup_trace
from jet_chain import quotient_step
from sqrt_quotient import quotient_fast
from curve import Curve


def radicand(b,c,p,n):
    """alpha^n via neighboring division polynomials at (0,0)."""
    b,c=b%p,c%p
    seed=(0,1,-b%p,-pow(b,3,p)%p,c*pow(b,5,p)%p)
    inv=pow(-b,-1,p)
    @lru_cache(None)
    def psi(j):
        if j<5:
            return seed[j]
        k=j//2
        if j%2:
            return (psi(k+2)*pow(psi(k),3,p)-psi(k-1)*pow(psi(k+1),3,p))%p
        return (psi(k)*inv*(psi(k+2)*psi(k-1)**2-psi(k-2)*psi(k+1)**2))%p
    sign=1 if n%2 else -1
    return sign*psi(n-2)*pow(b*psi(n-1),-1,p)%p


def full_step(b,c,p,factors,alpha):
    """Return normalized Weierstrass model, P', b', c', and (u,r,s,t).
    The user supplies prime p and exact point order. No torsion table is needed.
    """
    factors=tuple(factors)
    n=prod(factors)
    if p<5 or n<4 or gcd(n,p)!=1 or any(d<2 or (d!=2 and d%2==0) for d in factors):
        raise ValueError("requires p>=5 prime, N>=4 prime to p, and factors 2 or odd")
    E=Curve(p,(1-c)%p,-b%p,-b%p)
    S=(0,0)
    if not E.nonsingular() or E.mul(S,n) is not None:
        raise ValueError("invalid input Tate curve or order")
    if pow(alpha,n,p)!=radicand(b,c,p,n):
        raise ValueError("alpha does not satisfy the defining root equation")
    U=E.neg(S)
    scalar=b*alpha%p
    for d in factors:
        V,jet,at_s=subgroup_trace(E,S,U,scalar,n,d)
        F,Snew=quotient_step(E,S,[V]) if d==2 else quotient_fast(E,S,V,d)
        first,second,third=jet
        X,Y=E.neg(U)
        r=(X-(second-first**2))%p
        t=E.div(2*Y+E.a1*(X-r)-(third-3*first*second+2*first**3),2)
        n//=d
        if n>1:
            if not at_s or Snew is None:
                raise ValueError("incorrect order or degeneracy in subgroup calibration")
            scalar=scalar*at_s%p
        E,S,U=F,Snew,F.neg((r,t))
    s=E.div(3*r*r+2*E.a2*r+E.a4-E.a1*t,2*t+E.a1*r+E.a3)
    v2=(E.a2-s*E.a1+3*r-s*s)%p
    v3=(E.a3+r*E.a1+2*t)%p
    u=E.div(v3,v2)
    return {"curve":(E.a1,E.a2,E.a3,E.a4,E.a6),"point":(r,t),
            "tate":(E.div(-v2,u*u),(1-E.div(E.a1+2*s,u))%p),
            "change":(u,r,s,t),"alpha":alpha%p}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("p","b","c","alpha"):
        parser.add_argument("--"+name,type=int,required=True)
    parser.add_argument("--factors",nargs="+",type=int,required=True)
    args=parser.parse_args()
    print(full_step(args.b,args.c,args.p,args.factors,args.alpha))
