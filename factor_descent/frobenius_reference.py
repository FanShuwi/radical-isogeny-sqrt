"""Trace-zero complementary-degree oracle for the coprime semiprime test fixtures."""
from collections import Counter
from functools import lru_cache
from math import gcd, prod
import random

def add(P, Q, A, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    z, t = Q
    if x == z and (y+t) % p == 0:
        return None
    m = ((t-y) * pow(z-x, -1, p) if x != z else (3*x*x+A) * pow(2*y, -1, p)) % p
    X = (m*m-x-z) % p
    return X, (m*(x-X)-y) % p


def mul(k, P, A, p):
    out = None
    while k:
        if k & 1:
            out = add(out, P, A, p)
        k //= 2
        P = add(P, P, A, p)
    return out


def velu(A, B, p, xcoords, P=None):
    # Input contains one entry per NONZERO geometric kernel point, including
    # both occurrences of x for opposite points. Point images use x'=R(x)
    # and y'=y*R'(x) for a normalized short-Weierstrass quotient.
    Ap = (A-5*sum(3*x*x+A for x in xcoords)) % p
    Bp = (B-7*sum(5*x**3+3*A*x+2*B for x in xcoords)) % p
    if P is None:
        return Ap, Bp, None
    x, y = P
    X, deriv = x, 1
    for z, multiplicity in Counter(xcoords).items():
        assert multiplicity in (1, 2)
        if x == z:
            return Ap, Bp, None
        inv = pow(x-z, -1, p)
        t = multiplicity*(3*z*z+A)
        u = 4*(z**3+A*z+B)
        X += t*inv + u*inv**2
        deriv -= t*inv**2 + 2*u*inv**3
    return Ap, Bp, (X%p, y*deriv%p)


def scaled(A, B, P, u, p):
    return A*u**4 % p, B*u**6 % p, (P[0]*u**2 % p, P[1]*u**3 % p)


def sample(A, B, p, rng):
    # Uniform over finite and infinite points, with two slots per x.
    while True:
        slot = rng.randrange(2*p+1)
        if slot == 2*p:
            return None
        x, sign = divmod(slot, 2)
        z = (x**3+A*x+B) % p
        y = pow(z, (p+1)//4, p)
        if y*y % p == z and (y or not sign):
            return x, (-y if sign else y) % p


def point_order_bound(P, A, p, h, primes):
    n = h
    for r in primes:
        while n % r == 0 and mul(n//r, P, A, p) is None:
            n //= r
    return n


def trace_zero_step(A, B, p, P, N, factors, rng=None):
    """Return (normalized short a4, a6, next point) with uniform random sampling."""
    h = prod(r**e for r,e in factors.items())
    assert p % 4 == 3 and p+1 == N*h and gcd(N,p-1) == 1 and gcd(N,h) == 1
    rng = random.SystemRandom() if rng is None else rng
    # d=-1 represents the nonsquare. E^d has coefficients A, -B.
    U = mul(pow(1-p,-1,N), P, A, p)
    a, b = A, B
    at0, bt0 = A, -B % p
    at, bt = at0, bt0
    chain = []
    deg = 1
    while deg != h:
        T = mul(N, sample(at0,bt0,p,rng), at0, p)
        for aj, bj, roots in chain:
            T = velu(aj,bj,p,roots,T)[2]
        if T is None:
            continue
        m = point_order_bound(T,at,p,h//deg,factors)
        for r in factors:
            while m % r == 0:
                kernel_gen = mul(m//r,T,at,p)
                K = kernel_gen
                roots = []
                while K is not None:
                    roots.append(K[0])
                    K = add(K, kernel_gen, at, p)
                assert len(roots) == r-1
                chain.append((at,bt,roots))
                at,bt,T = velu(at,bt,p,roots,T)
                a,b,U = velu(a,b,p,[-x % p for x in roots],U)
                assert a == at and (b+bt) % p == 0
                m //= r
                deg *= r
    return scaled(a,b,U,pow(h,-1,p),p)


def radical_alpha(b, c, p, N):
    """Chosen base-field root of -1/(b^2 U_(N-2)); gcd(N,p-1)=1."""
    a1, a2, a3 = (1-c) % p, -b % p, -b % p
    b4, b6, b8 = a1*a3, a3*a3, a2*a3*a3
    initial = (0, 1, a3, b8 % p, a3*(b4*b8-b6*b6) % p)
    inv2 = pow(a3, -1, p)

    @lru_cache(maxsize=None)
    def psi(n):
        if n < len(initial):
            return initial[n]
        k = n//2
        if n % 2:
            return (psi(k+2)*pow(psi(k),3,p)-psi(k-1)*pow(psi(k+1),3,p))%p
        return psi(k)*inv2*(psi(k+2)*psi(k-1)**2-psi(k-2)*psi(k+1)**2)%p
    rad = (-1 if N%2==0 else 1)*psi(N-2)*pow(b*psi(N-1),-1,p) % p
    return pow(rad, pow(N,-1,p-1),p)


def tate_normalization(a1, a2, a3, a4, r, t, p):
    """Return Tate parameters and old=(u²*x+r, u³*y+s*u²*x+t)."""
    s = (3*r*r+2*a2*r+a4-a1*t)*pow(2*t+a1*r+a3,-1,p) % p
    v2 = (a2-s*a1+3*r-s*s) % p
    v3 = (a3+r*a1+2*t) % p
    u = v3*pow(v2,-1,p)%p
    bp = -v2*pow(u,-2,p)%p
    cp = (1-(a1+2*s)*pow(u,-1,p))%p
    return bp, cp, r, t, u, s


def step_tate(b,c,p,N,factors,rng=None):
    """Return b',c',r,t,u,s,alpha in input-normalized long Weierstrass coordinates."""
    a1,a2,a3 = (1-c)%p,-b%p,-b%p
    H=(a1*a1+4*a2)*pow(12,-1,p)%p
    L=a1*a3*pow(2,-1,p)%p
    A=(L-3*H*H)%p
    B=(2*H**3-H*L+a3*a3*pow(4,-1,p))%p
    P=(H, a3*pow(2,-1,p)%p)
    Ap,Bp,(X,Y)=trace_zero_step(A,B,p,P,N,factors,rng)
    r=(X-H)%p
    t=(Y-(a1*r+a3)*pow(2,-1,p))%p
    a4=(Ap+3*H*H-L)%p
    alpha=radical_alpha(b,c,p,N)
    return (*tate_normalization(a1,a2,a3,a4,r,t,p),alpha)
