"""Check labelled non-base-field roots via the bounded-factor descent over F_(p^2).
Input curves, kernels and radicands remain defined over F_p. This adapter checks
the field-generic small-factor arithmetic. The public CLI accepts prime-field roots.
"""
from curve import Curve
from direct_reference import reference
from balanced_smooth import full_step
from radical_fast import radicand
from direct_reference import split


class Quad:
    __slots__=("a","b","p","d")
    def __init__(self,a,b,p,d):
        self.a,self.b,self.p,self.d=a%p,b%p,p,d

    def _pair(self,other):
        if isinstance(other,Quad):
            if other.p != self.p or other.d != self.d:
                raise ValueError("incompatible fields")
            return other.a,other.b
        return other,0

    def __repr__(self):
        return f"({self.a}+{self.b}u)"
    def __mod__(self,n):
        assert n==self.p
        return self
    def __bool__(self):
        return bool(self.a or self.b)
    def __eq__(self,other):
        if isinstance(other,Quad):
            return (self.p,self.d,self.a,self.b)==(other.p,other.d,other.a,other.b)
        return isinstance(other,int) and self.b==0 and self.a==other
    def __hash__(self):
        return hash(self.a) if self.b==0 else hash((self.p,self.d,self.a,self.b))
    def __neg__(self):
        return Quad(-self.a,-self.b,self.p,self.d)
    def __add__(self,v):
        a,b=self._pair(v)
        return Quad(self.a+a,self.b+b,self.p,self.d)
    __radd__=__add__
    def __sub__(self,v):
        return self+(-v)
    def __rsub__(self,v):
        return -self+v
    def __mul__(self,v):
        a,b=self._pair(v)
        return Quad(self.a*a+self.d*self.b*b,self.a*b+self.b*a,self.p,self.d)
    __rmul__=__mul__
    def __pow__(self,n,mod=None):
        if mod is not None and mod!=self.p:
            raise ValueError("wrong modulus")
        if n<0:
            z=pow(self.a*self.a-self.d*self.b*self.b,-1,self.p)
            return Quad(self.a*z,-self.b*z,self.p,self.d)**(-n)
        acc=Quad(1,0,self.p,self.d)
        base=self
        while n:
            if n&1:
                acc=acc*base
            base=base*base
            n//=2
        return acc


def run():
    count=empty_base=0
    used=set()
    for p in (5,7,11,13,17,19,23,29,31):
        d=next(i for i in range(2,p) if pow(i,(p-1)//2,p)==p-1)
        for b in range(1,p):
            for c in range(p):
                E=Curve(p,(1-c)%p,-b%p,-b%p)
                if not E.nonsingular():
                    continue
                P=(0,0)
                mult=[]
                while P is not None and len(mult)<30:
                    mult.append(P)
                    P=E.add(P,(0,0))
                n=len(mult)+1
                if P is not None or n<4 or n%p==0 or max(split(n))>5 or (p,n) in used:
                    continue
                rho=radicand(b,c,p,n)
                roots=[z for j in range(1,p) for i in range(p)
                       if (z:=Quad(i,j,p,d))**n==rho]
                if not roots:
                    continue
                nobase=not any(pow(i,n,p)==rho for i in range(1,p))
                for root in roots:
                    out=full_step(b,c,p,split(n),root)
                    expected=reference(E,b,c,root,n)
                    assert out['point']==expected
                    conjugate=Quad(root.a,-root.b,p,d)
                    other=full_step(b,c,p,split(n)[::-1],conjugate)
                    assert all(z**p==v for z,v in zip(out['point'],other['point']))
                    count+=1
                    empty_base+=int(nobase)
                used.add((p,n))
    print(f"{count} non-base-field labelled roots across {len(used)} field/order pairs, including {empty_base} branches on inputs with no root in F_p")
    assert count and empty_base

if __name__=='__main__':
    run()
