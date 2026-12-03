"""Certified large-prime example: one pointed isogeny from two degree-two quotients.

This demonstration uses p=4*ell-1, E:y^2=x^3+x and the smooth complementary
kernel on the quadratic twist. Python 3.8+, standard library only.
"""
from math import gcd,isqrt
from time import perf_counter
from complement_check import add, mul, velu, scale_curve, scale_point, twist

ELL=46921*2**240+1
PCHAR=4*ELL-1
E=(1,0)


def lifts(curve,p):
    a,b=curve
    for x in range(1,p):
        y2=(x**3+a*x+b)%p
        y=pow(y2,(p+1)//4,p)
        if y*y%p==y2:
            yield x,y


def certify_inputs(ell,p):
    # Pocklington for ell, using its known factor F=2^240 > sqrt(ell).
    F=1<<240
    assert (ell-1)%F==0 and F*F>ell
    witness=next(a for a in range(2,100)
                 if pow(a,ell-1,ell)==1 and gcd(pow(a,(ell-1)//2,ell)-1,ell)==1)
    # Goldwasser--Kilian criterion for p. Affine point P has exact prime
    # order ell over each prime divisor of p (inverses checked by pow).
    # For a composite p, Hasse at any r<=sqrt(p) rules this out.
    P=next(P for R in lifts(E,p) if (P:=mul(4,R,E,p)) is not None)
    assert p%4==3 and gcd(4,p)==1 and ell>(isqrt(isqrt(p))+2)**2
    assert mul(ell,P,E,p) is None
    return P,witness


def two_step(curve,xt,p):
    # The kernel's abscissa on E is opposite its F_p-twist abscissa.
    D=twist(curve,p)
    out,forward=velu(curve,[(-xt%p,True)],p)
    dout,twisted=velu(D,[(xt,True)],p)
    assert dout==twist(out,p)
    # The other two roots of the source cubic both map to -2*x_T.
    cod,raw=velu(out,[(2*xt%p,True)],p)
    inv2=pow(2,-1,p)
    assert scale_curve(cod,inv2,p)==curve
    return out,forward,twisted,lambda Q:scale_point(raw(Q),inv2,p)


def tate_model(curve,P,p):
    """Return b,c and x=u²X+r, y=u³Y+s*u²X+t from Tate to short."""
    a,_=curve
    r,t=P
    s=(3*r*r+a)*pow(2*t,-1,p)%p
    u=2*t*pow(3*r-s*s,-1,p)%p
    b=-2*t*pow(u,-3,p)%p
    c=(1-2*s*pow(u,-1,p))%p
    assert (3*r-s*s)*pow(u,-2,p)%p==(-b)%p
    return b,c,(u,r,s,t)


def step(ell,p,P):
    E0=E
    D=twist(E,p)
    # Kernel of complementary isogeny has order 4 and is cyclic here.
    T=next(T for R in lifts(D,p)
           if (T:=mul(ell,R,D,p)) is not None and mul(2,T,D,p) is not None)
    T2=mul(2,T,D,p)
    assert mul(2,T2,D,p) is None
    E1,f1,f1t,dual1=two_step(E0,T2[0],p)
    T1=f1t(T)
    assert T1 is not None and mul(2,T1,twist(E1,p),p) is None
    E2,f2,_,dual2=two_step(E1,T1[0],p)
    Eprime=scale_curve(E2,ell,p)
    Pprime=scale_point(f2(f1(mul((ell+1)//2,P,E,p))),ell,p)
    x,y=Pprime
    assert (y*y-x**3-Eprime[0]*x-Eprime[1])%p==0
    assert mul(ell,Pprime,Eprime,p) is None and Pprime is not None
    # Exact membership check in the labelled rational fibre.
    # [4]*dual_phi=(1+pi)*dual_g, so rational P' is tested by
    # [4]P=[2]*dual_g(P'). gcd(ell,4)=1.
    def dual_g(Q):
        return dual1(dual2(scale_point(Q,pow(ell,-1,p),p)))
    assert mul(2,dual_g(Pprime),E,p)==mul(4,P,E,p)
    assert Eprime[1]!=0  # j differs from j(E)=1728.
    return Eprime,Pprime


if __name__=='__main__':
    start=perf_counter()
    P,witness=certify_inputs(ELL,PCHAR)
    certified=perf_counter()
    Eprime,Pprime=step(ELL,PCHAR,P)
    end=perf_counter()
    print('ell =',ELL, 'bits =',ELL.bit_length(),'Pocklington witness =',witness)
    print('p =',PCHAR,'bits =',PCHAR.bit_length(),'certificate input P =',P)
    print('Eprime =',Eprime,'Pprime =',Pprime)
    print('Tate parameters and change of variables:',tate_model(Eprime,Pprime,PCHAR))
    print('primality certificate seconds:',certified-start)
    print('step including verification seconds:',end-certified)
