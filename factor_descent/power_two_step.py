"""One point-labelled 2^e radical step given alpha, over an odd prime field.

Only the test driver enumerates the inputs' radical roots and computes direct
reference formulas. The algorithm uses field operations, including inversions,
and builds no field-order-sized table or large torsion polynomial.
"""


class Fibre:
    """F_p[X]/(X^2 - dX + k); elements are coefficient pairs."""
    def __init__(self, p, d, k):
        self.p, self.d, self.k = p, d % p, k % p

    def mul(self, u, v):
        a,b = u
        c,d = v
        z = b*d
        return ((a*c-self.k*z) % self.p, (a*d+b*c+self.d*z) % self.p)

    def inverse(self, u):
        a,b = u
        den = pow((a*a+a*b*self.d+self.k*b*b) % self.p, -1, self.p)
        return ((a+b*self.d)*den % self.p, -b*den % self.p)

    def div(self, u, v):
        return self.mul(u, self.inverse(v))

    def power(self, u, exponent):
        result = (1,0)
        while exponent:
            if exponent % 2:
                result = self.mul(result,u)
            u = self.mul(u,u)
            exponent //= 2
        return result

    def scale(self, u, k):
        return (k*u[0] % self.p, k*u[1] % self.p)

    def line(self, y, slope, intercept):
        return ((y[0]-intercept) % self.p, (y[1]-slope) % self.p)


def tangent(curve, P, p):
    a2,a4,_ = curve
    x,y = P
    return (3*x*x+2*a2*x+a4)*pow(2*y,-1,p) % p


def double(curve, P, p):
    if P is None or P[1] == 0:
        return None
    x,y = P
    m = tangent(curve,P,p)
    x2 = (m*m-curve[0]-2*x) % p
    return (x2, (m*(x-x2)-y) % p)


def forward(A,B,e,P,p):
    if P is None or P[0] == e:
        return None
    u = (P[0]-e) % p
    recip = pow(u,-1,p)
    return ((u+A+B*recip)%p, P[1]*(1-B*recip*recip)%p)


def dual_line(P,e,A,K,p):
    """On a dual fibre above P, y=mX+b; its x-polynomial is X²-dX+K."""
    q,z = P
    d = (4*(q-e)+2*A) % p
    delta = (d*d-4*K) % p
    recip = pow(delta,-1,p)
    return d, 8*z*d*recip % p, -16*z*K*recip % p


def miller_doublings(C,P,e,Qy,F):
    """Normalized f_{2^e,P} in a fibre of the dual map; P has order 2^e."""
    acc = (1,0)
    for _ in range(e):
        acc = F.mul(acc,acc)
        x,y = P
        if y == 0:
            g = (-x % F.p,1)
            P = None
        else:
            m = tangent(C,P,F.p)
            S = double(C,P,F.p)
            # -line/vertical is monic in t=-x/y at infinity.
            line = F.line(Qy,m,y-m*x)
            g = F.div(F.scale(line,-1),(-S[0] % F.p,1))
            P = S
        acc = F.mul(acc,g)
    assert P is None
    return acc


def full_step(p,b,c,N,alpha):
    """Return the normalized quotient, selected point, next Tate parameters and change.

    alpha=-beta, N >= 4 a power of two, char(F_p) does not divide 2N,
    (0,0) has exact order N and alpha is the input radical's specified root.
    Inversions use Python modular inverse. No general-purpose ECC package is used.
    """
    if N<4 or N & (N-1) or p%2==0:
        raise ValueError("Expected N a power of two at least 4 and an odd prime field")
    half = pow(2,-1,p)
    a1, a3 = (1-c) % p, -b % p
    C = ((-b + (a1*half)**2) %p, a1*a3*half %p, (a3*half)**2 %p)
    P = (0,a3*half %p)
    Q = (0,-P[1] %p)
    r = b*alpha %p
    shift=0
    for k in range(N.bit_length()-1,0,-1):
        ni = 1 << (k-1)
        T = P
        for _ in range(k-1):
            T = double(C,T,p)
        if T is None or T[1]:
            raise ValueError("The marked point has incorrect order")
        e = T[0]
        A = (3*e+C[0]) %p
        B = (3*e*e+2*C[0]*e+C[1]) %p
        K = (A*A-4*B) %p
        next_curve = (-2*A %p,K,0)
        S = forward(A,B,e,P,p)
        d,qm,qb=dual_line(Q,e,A,K,p)
        F=Fibre(p,d,K)
        Qy=(qb,qm)
        if S is None:
            # Last layer: the preimages of the marked 2-torsion point have y=0.
            h=F.scale(F.div(Qy,(0,1)),-half)
            f=(1,0)
        else:
            _,m,t=dual_line(P,e,A,K,p)
            den_slope=S[1]*pow(S[0],-1,p) %p
            h=F.scale(F.div(F.line(Qy,m,t),F.line(Qy,den_slope,0)),half)
            f=miller_doublings(next_curve,S,k-1,Qy,F)
        u,v=F.mul(F.power(h,ni),f)
        x=(pow(r,ni,p)-u)*pow(v,-1,p) %p
        if (x*x-d*x+K) %p:
            raise ValueError("Input radical does not select a point in the fibre")
        r=r*pow((h[0]+h[1]*x) %p,-1,p) %p
        Q=(x,(qm*x+qb)%p)
        shift=(shift+A-e) %p
        P,C=S,next_curve
    assert r==1
    # Undo accumulated x translations and the initial square completion, after negating Q.
    x=(Q[0]-shift) %p
    y=(-Q[1]-(a1*x+a3)*half) %p
    a2c,a4c,a6c=C
    quotient=(a1, -b %p, a3,
              (3*shift**2+2*a2c*shift+a4c-a1*a3*half) %p,
              (shift**3+a2c*shift**2+a4c*shift+a6c-(a3*half)**2) %p)
    W=(Q[0],-Q[1] %p)
    twice=double(C,W,p)
    u=2*W[1]*pow(W[0]-twice[0],-1,p)%p
    slope=(tangent(C,W,p)-a1*half)%p
    next_b=(twice[0]-W[0])*pow(u*u,-1,p)%p
    next_c=(1-(a1+2*slope)*pow(u,-1,p))%p
    return {"curve":quotient,"point":(x,y),"change":(u,x,slope,y),
            "tate":(next_b,next_c),"alpha":alpha%p}


def selected_step(p,b,c,N,alpha):
    return full_step(p,b,c,N,alpha)["point"]


def radicand(p,b,c,N):
    """Decru's rho_N=alpha^N for even N, via a cached binary division-polynomial net."""
    from functools import lru_cache
    if N<4 or N & (N-1):
        raise ValueError("This implementation specializes to powers of two")
    inv_w2=pow(-b,-1,p)
    seed=(0,1,-b %p,-pow(b,3,p) %p,c*pow(b,5,p) %p)
    @lru_cache(maxsize=None)
    def W(n):
        if n<5:
            return seed[n]
        m=n//2
        if n%2:
            return (W(m+2)*pow(W(m),3,p)-W(m-1)*pow(W(m+1),3,p))%p
        return W(m)*inv_w2*(W(m+2)*pow(W(m-1),2,p)-W(m-2)*pow(W(m+1),2,p))%p
    return -W(N-2)*pow(b*W(N-1),-1,p)%p
