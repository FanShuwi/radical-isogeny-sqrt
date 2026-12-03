"""Selected-root smooth isogeny, using constant-size cocycles and three jets.
Prime fields p >= 5. Known factorization and alpha supplied. No point enumeration.
Linear in each small factor for the subgroup sums, logarithmic binary powering.
"""
from math import factorial
from curve import Curve


def quotient_step(E, S, kernel):
    p = E.p
    b2 = E.a1**2 + 4*E.a2
    b4 = E.a1*E.a3 + 2*E.a4
    t = w = 0
    for x,y in kernel:
        v = 6*x*x+b2*x+b4
        t += v
        w += (2*y+E.a1*x+E.a3)**2+x*v
    t, w = E.div(t,2), E.div(w,2)
    F = Curve(p,E.a1,E.a2,E.a3,(E.a4-5*t)%p,(E.a6-b2*t-7*w)%p)
    if S in kernel:
        return F,None
    x,y = S
    for R in kernel:
        X,Y = E.add(S,R)
        x += X-R[0]
        y += Y-R[1]
    return F,(x%p,y%p)


def leading(E, U, V, X):
    """Leading coefficient of inverse chord g(U,-V) at X (invariant local tangent)."""
    x,y = X
    p = E.p
    dx = (2*y+E.a1*x+E.a3) % p
    dy = (3*x*x+2*E.a2*x+E.a4-E.a1*y) % p
    d2x = (2*dy + E.a1*dx) % p
    d2y = ((6*x+2*E.a2)*dx-E.a1*dy) % p
    d3x = (2*d2y+E.a1*d2x) % p
    d3y = (6*dx*dx+(6*x+2*E.a2)*d2x-E.a1*d2y) % p
    xx = (x,dx,d2x,d3x)
    yy = (y,dy,d2y,d3y)
    if U == V:
        num = [1]
        den = [(x-U[0])%p,dx,d2x]
    else:
        slope = E.slope(U,E.neg(V))
        R = E.add(U,E.neg(V))
        num = [(x-R[0])%p,dx,d2x]
        den = [(y-U[1]-slope*(x-U[0]))%p] + [(yy[j]-slope*xx[j])%p for j in (1,2,3)]
    i = next(i for i,v in enumerate(num) if v)
    j = next(j for j,v in enumerate(den) if v)
    return i-j, E.div(num[i]*factorial(j),den[j]*factorial(i))


def compose(E,U,left,right):
    """Compose two non-wrapping powers, represented by a point and a scalar."""
    if left is None:
        return right
    if right is None:
        return left
    V,a = left
    W,b = right
    R = E.add(V,W)
    assert R is not None
    ord_at_V, lead_at_V = leading(E,U,W,V)
    def order(Z):
        return 2 if Z == U else 1
    assert order(V)+ord_at_V == order(R)
    sign = 1 if (V == U) == (R == U) else -1
    return R, sign*a*b*lead_at_V % E.p


def power(E,U,base,k):
    result = None
    while k:
        if k & 1:
            result = compose(E,U,result,base)
        k //= 2
        if k:
            base = compose(E,U,base,base)
    return result


def at_origin(E,U,V,c):
    """First three invariant derivatives of the calibrated reciprocal chord at O."""
    if U == V:
        t1,t2,t3 = 0,1,E.a1
    else:
        slope = E.slope(U,E.neg(V))
        xR,_ = E.add(U,E.neg(V))
        t1,t2,t3 = -1,slope,xR-slope*slope
    return tuple(c*j % E.p for j in (
        t1, 2*t2-E.a1*t1, 6*t3-6*E.a1*t2+(E.a1**2-2*E.a2)*t1))
