#!/usr/bin/env python3
"""Verify a block radical step against direct moments and a separate Velu map.

Pure Python, with schoolbook polynomial arithmetic. The giant evaluations
use a subproduct/remainder tree. This is a correctness checker, not a benchmark.
"""
import argparse
from dataclasses import dataclass
from math import isqrt, prod

PATTERNS = ((1,), (2,), (1, 1), (2, 1), (1, 1, 1))


@dataclass(frozen=True)
class Curve:
    p: int
    a1: int
    a2: int
    a3: int
    a4: int = 0
    a6: int = 0

    def contains(self, Q):
        if Q is None:
            return True
        x, y = Q
        return (y*y + self.a1*x*y + self.a3*y - x**3 - self.a2*x*x -
                self.a4*x - self.a6) % self.p == 0

    def neg(self, Q):
        return None if Q is None else (Q[0], (-Q[1]-self.a1*Q[0]-self.a3) % self.p)

    def slope(self, Q, R):
        x, y = Q
        if Q == R:
            num = 3*x*x + 2*self.a2*x + self.a4 - self.a1*y
            den = 2*y + self.a1*x + self.a3
        else:
            num, den = R[1] - y, R[0] - x
        return num * pow(den, -1, self.p) % self.p

    def add(self, Q, R):
        if Q is None or R is None:
            return Q if R is None else R
        if self.neg(Q) == R:
            return None
        s = self.slope(Q, R)
        x = (s*s + self.a1*s - self.a2 - Q[0] - R[0]) % self.p
        y = (s*(Q[0]-x) - Q[1] - self.a1*x - self.a3) % self.p
        return x, y

    def mul(self, k, Q):
        result = None
        while k:
            if k % 2:
                result = self.add(result, Q)
            Q = self.add(Q, Q)
            k //= 2
        return result


def successive(E, Q, P, n):
    """Q+P through Q+nP (inclusive)."""
    for _ in range(n):
        Q = E.add(Q, P)
        yield Q


def trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


class Polys:
    """Polynomials over Fp and pairs A+B*y in its elliptic coordinate ring."""

    def __init__(self, E):
        self.p = E.p
        self.cubic = [E.a6, E.a4, E.a2, 1]
        self.ycoef = [-E.a3, -E.a1]

    def add(self, a, b):
        s = [0] * max(len(a), len(b))
        for i, t in enumerate(a):
            s[i] = t
        for i, t in enumerate(b):
            s[i] = (s[i] + t) % self.p
        return trim(s)

    def scale(self, a, c):
        return trim([v*c % self.p for v in a])

    def mul(self, a, b):
        if not a or not b:
            return []
        s = [0] * (len(a) + len(b) - 1)
        for i, t in enumerate(a):
            for j, u in enumerate(b):
                s[i+j] += t*u
        return trim([v % self.p for v in s])

    def divmod_monic(self, a, b):
        assert b[-1] == 1
        rem = trim(a[:])
        quot = [0] * max(0, len(rem)-len(b)+1)
        while len(rem) >= len(b):
            i, c = len(rem)-len(b), rem[-1]
            quot[i] = c
            for j, d in enumerate(b):
                rem[i+j] = (rem[i+j] - c*d) % self.p
            trim(rem)
        return trim(quot), rem

    def ec_mul(self, U, V):
        a, b = U
        c, d = V
        bd = self.mul(b, d)
        const = self.add(self.mul(a, c), self.mul(bd, self.cubic))
        linear = self.add(self.add(self.mul(a, d), self.mul(b, c)),
                          self.mul(bd, self.ycoef))
        return const, linear


class EvaluationTree:
    """One product tree for all A(X), B(X), and D(X) evaluations."""
    def __init__(self, ring, xs):
        self.ring = ring
        mid = len(xs)//2
        if len(xs) == 1:
            self.children = ()
            self.modulus = [(-xs[0]) % ring.p, 1]
        else:
            self.children = (EvaluationTree(ring, xs[:mid]), EvaluationTree(ring, xs[mid:]))
            self.modulus = ring.mul(self.children[0].modulus, self.children[1].modulus)

    def evaluate(self, poly):
        _, r = self.ring.divmod_monic(poly, self.modulus)
        if not self.children:
            return [r[0] if r else 0]
        return self.children[0].evaluate(r) + self.children[1].evaluate(r)


def reference(E, N, b, beta):
    """Decru, ePrint 2026/2595 (also 2026/2661, Theorem 2.2, for odd N)."""
    p, P = E.p, (0, 0)
    xs = [R[0] for R in successive(E, P, P, N-3)]
    rho = pow(b*b*prod(xs), -1, p)
    alpha = -beta % p
    hs = [alpha]
    for x in xs:
        hs.append(hs[-1]*alpha*x % p)
    ans = [sum(prod(hs[i+t]**w for t,w in enumerate(pat))
               for i in range(len(hs)-len(pat)+1)) % p for pat in PATTERNS]
    return rho, ans, hs[-1]


def fraction_sum(ring, terms):
    """Balanced rational sum of triples (A,B,D) representing (A+By)/D."""
    if len(terms) == 1:
        return terms[0]
    mid = len(terms)//2
    a,b,d = fraction_sum(ring,terms[:mid])
    u,v,f = fraction_sum(ring,terms[mid:])
    return (ring.add(ring.mul(a,f),ring.mul(u,d)),
            ring.add(ring.mul(b,f),ring.mul(v,d)),ring.mul(d,f))


def block_verify(E, N, b, m, beta_selector):
    p, P = E.p, (0, 0)
    ring = Polys(E)
    babies = [None] + list(successive(E, None, P, m+1))
    # Each independent rational g_j is of bounded degree, including its denominator.
    gs = [([1],[],[1])]
    calibration = b
    for j, R in enumerate(babies[1:], 1):
        if j >= 2:
            calibration = calibration*R[0] % p
        lam = E.slope(E.neg(P), E.neg(R))
        gs.append((ring.scale([0,(E.a1+lam) % p], calibration), [calibration],
                   ring.mul([0,1],[(-R[0]) % p,1])))

    starts = list(range(1,N-1,m))
    giants = {i: E.mul(i,P) for i in starts}
    excluded_xs = {R[0] for R in babies[1:]}
    eligible = [i for i in starts if i+m+1 <= N-2 and giants[i][0] not in excluded_xs]
    good = set(eligible)
    if eligible:
        tree = EvaluationTree(ring, [giants[i][0] for i in eligible])

        def evaluate_fraction(fun):
            av,bv,dv = (tree.evaluate(a) for a in fun)
            return [(a+z*giants[i][1])*pow(d,-1,p) % p
                    for i,a,z,d in zip(eligible,av,bv,dv)]

        g_m = dict(zip(eligible, evaluate_fraction(gs[m])))
    else:
        g_m = {}

    # Exceptional and boundary blocks have at most m+2 consecutive scalars.
    partial = {}
    for i in starts:
        if i in good:
            continue
        v = [1]
        for R in successive(E, giants[i], P, min(m+1, N-2-i)):
            v.append(v[-1]*R[0] % p)
        partial[i] = v
        g_m[i] = v[min(m, N-2-i)]
    radicand = pow(b*b*prod(g_m.values()), -1, p)
    beta = beta_selector(radicand)
    assert pow(beta,N,p) == (-1)**(N+1)*radicand % p
    alpha = -beta % p

    batch = {}
    for pat in PATTERNS:
        if not eligible:
            batch[pat] = {}
            continue
        terms = []
        for j in range(m):
            num = ([1], [])
            den = [1]
            for t,w in enumerate(pat):
                for _ in range(w):
                    num = ring.ec_mul(num, gs[j+t][:2])
                    den = ring.mul(den,gs[j+t][2])
            factor = pow(alpha, sum((j+t)*w for t,w in enumerate(pat)), p)
            terms.append((ring.scale(num[0], factor),ring.scale(num[1], factor),den))
        batch[pat] = dict(zip(eligible, evaluate_fraction(fraction_sum(ring,terms))))

    moments = [0]*len(PATTERNS)
    h = alpha
    for i in starts:
        if i in good:
            for k, pat in enumerate(PATTERNS):
                moments[k] = (moments[k]+pow(h,sum(pat),p)*batch[pat][i]) % p
        else:
            hs = [h*pow(alpha,j,p)*v % p for j,v in enumerate(partial[i])]
            for k, pat in enumerate(PATTERNS):
                end = min(m, N-2-i-len(pat)+2)
                moments[k] += sum(prod(hs[j+t]**w for t,w in enumerate(pat)) for j in range(end))
                moments[k] %= p
        jump = min(m, N-2-i)
        h = h*pow(alpha,jump,p)*g_m[i] % p
    return radicand, beta, moments, h, len(eligible)


def next_point(E, b, c, beta, moments, last):
    p = E.p
    inv = pow(-beta, -1, p)
    half = pow(2,-1,p)
    m1,m11,m2,m12,m3 = moments
    s1, s11 = b*m1 % p, b*b*m11 % p
    s2, s12 = (b*inv*m2-b*last) % p, b*b*inv*m12 % p
    s3 = (inv**3*m3-last*last*inv**2-last*inv) % p
    u, s = (1+3*s1-s3) % p, (2*s1-s2) % p
    r = ((s1+s2)*(1-s3)+3*half*(s1*s1-s11)-s12) % p
    t = half*(u*(3*r-b-(1-c)*s-s*s)+b-(1-c)*r) % p
    assert u != 0
    return r, t


def velu_at(E, P, T, N):
    """Sum on the source; if N*T=P then the output has dual image P."""
    coords = list(T)
    for K in successive(E, None, P, N-1):
        U = E.add(T,K)
        assert U is not None
        for i in range(2):
            coords[i] += U[i]-K[i]
    return tuple(c % E.p for c in coords)


def prime(q):
    return q >= 2 and all(q%d for d in range(2,isqrt(q)+1))


def prime_divisors(n):
    return [d for d in range(2,n+1) if n % d == 0 and prime(d)]


def has_exact_order(E,Q,n):
    return E.mul(n,Q) is None and all(E.mul(n//q,Q) is not None for q in prime_divisors(n))


def make_examples(N, count):
    """Trace-zero y²=x³+x at p=-1 mod 4*N² supplies rational N²-torsion."""
    produced=0
    for k in range(1,10000):
        p = 4*k*N*N-1
        if not prime(p):
            continue
        base = Curve(p,0,0,0,1)
        seen = set()
        for x in range(2,min(p,300)):
            rhs = (x**3+x) % p
            y = pow(rhs,(p+1)//4,p)
            if y*y % p != rhs:
                continue
            T = base.mul(4*k,(x,y))
            P = base.mul(N,T)
            if not has_exact_order(base,P,N):
                continue
            xq,yq=P
            s = base.slope(P,P)
            dx = (base.mul(2,P)[0]-xq) % p
            u = -2*yq*pow(dx,-1,p) % p
            b = dx*pow(u,-2,p) % p
            c = (1-2*s*pow(u,-1,p)) % p
            if (b,c) in seen:
                continue
            seen.add((b,c))
            tate = Curve(p,(1-c)%p,-b,-b)
            t = ( (T[0]-xq)*pow(u,-2,p) % p,
                  (T[1]-yq-s*(T[0]-xq))*pow(u,-3,p) % p )
            assert tate.contains(t) and tate.mul(N,t) == (0,0)
            yield tate, b,c,t
            produced += 1
            if produced == count:
                return
            break   # vary both characteristic and curve


def velu_codomain(E,P,T,N):
    """Recover the two unknown Velu coefficients from two independent image evaluations."""
    x1,y1 = velu_at(E,P,T,N)
    x2,y2 = velu_at(E,P,E.add(T,T),N)
    def rhs(x,y):
        return (y*y+E.a1*x*y+E.a3*y-x**3-E.a2*x*x) % E.p
    a4 = (rhs(x2,y2)-rhs(x1,y1))*pow(x2-x1,-1,E.p) % E.p
    a6 = (rhs(x1,y1)-a4*x1) % E.p
    return Curve(E.p,E.a1,E.a2,E.a3,a4,a6), (x1,y1)


def image_of_other_two_torsion(E,N):
    """Independent Velu image of W in E[2] outside the even kernel.

    For our trace-zero examples only the kernel's order-two point is rational.
    The other two are conjugates; their difference lies in the kernel, so their
    images agree. Evaluate the x-only Velu equation in the quadratic algebra
    containing x(W); its result descends to the prime field.
    """
    p = E.p
    half = pow(2,-1,p)
    x0 = E.mul(N//2,(0,0))[0]
    b2 = (E.a1**2+4*E.a2) % p
    b4 = (2*E.a4+E.a1*E.a3) % p
    # F(X)/4 = (X-x0)(X²+c1*X+c0).
    c1 = (b2*half**2+x0) % p
    c0 = (b4*half+c1*x0) % p
    def mul(l,r):
        a,b=l
        c,d=r
        return ((a*c-b*d*c0) % p,(a*d+b*c-b*d*c1) % p)
    A,B=0,1
    for K in successive(E,None,(0,0),N//2):
        x,y=K
        norm=(x*x+c1*x+c0) % p
        scale=pow(norm,-1,p)
        inverse=((-c1-x)*scale % p, -scale % p)
        U=(2*y+E.a1*x+E.a3)**2 % p
        V=(6*x*x+b2*x+b4) % p
        if U == 0:
            V=V*half % p
        invsquare=mul(inverse,inverse)
        A=(A+V*inverse[0]+U*invsquare[0]) % p
        B=(B+V*inverse[1]+U*invsquare[1]) % p
    assert B == 0
    return A, (-(E.a1*A+E.a3)*half) % p


def check_case(E,N,b,c,T,sizes):
    p = E.p
    P = (0,0)
    E2,independent = velu_codomain(E,P,T,N)
    assert E.mul(N,T) == P
    tested = batched = sqrt_batched = 0
    num_roots = 1 if N%2 else 2
    expected = {independent}
    if N%2 == 0:
        W2 = image_of_other_two_torsion(E,N)
        assert E2.contains(W2) and has_exact_order(E2,W2,2)
        expected.add(E2.add(independent,W2))
    def roots(rho):
        if N%2:
            return [pow(rho,pow(N,-1,p-1),p)]
        # p == -1 modulo 4*N². gcd(N,p-1)=2; take an odd-subgroup root
        # then choose between its two square roots, as p=3 mod 4.
        target = -rho % p
        q = (p-1)//2
        z = pow(target,pow(N//2,-1,q),p)
        root = pow(z,(p+1)//4,p)
        result = sorted({root,-root % p})
        assert len(result)==2 and all(pow(r,N,p)==target for r in result)
        return result
    for m in sizes:
        images = []
        for branch in range(num_roots):
            selector = lambda rho: roots(rho)[branch]
            rho,beta,moments,last,ngiant = block_verify(E,N,b,m,selector)
            assert (rho,moments,last) == reference(E,N,b,beta), (N,p,m)
            image = next_point(E,b,c,beta,moments,last)
            assert E2.contains(image) and has_exact_order(E2,image,N), (N,p,m,image)
            images.append(image)
            tested += 1
            batched += ngiant
            if m == sizes[-1]:
                sqrt_batched += ngiant
        assert set(images) == expected and len(expected)==num_roots, (N,p,m,expected,images)
    return tested,batched,sqrt_batched


def ordinary_all_roots():
    """Independent fixtures with E[N] rational and T of exact order N².

    W generates E[N] modulo the specified kernel, so the N direct Velu images
    of T+jW give the full distinguished coset above P. No branch ordering is
    assumed. Both fixtures are ordinary since their point counts equal N³.
    """
    examples = ((5,131,2,111,(1,30),(2,56)),(7,337,5,90,(1,38),(8,110)))
    total = 0
    for N,p,a,d,T,W in examples:
        base = Curve(p,0,0,0,a,d)
        assert base.contains(T) and base.contains(W)
        assert has_exact_order(base,T,N*N) and has_exact_order(base,W,N)
        P = base.mul(N,T)
        assert W not in set(successive(base,None,P,N))
        xq,yq = P
        s = base.slope(P,P)
        dx = (base.mul(2,P)[0]-xq) % p
        u = -2*yq*pow(dx,-1,p) % p
        b = dx*pow(u,-2,p) % p
        c = (1-2*s*pow(u,-1,p)) % p
        E = Curve(p,(1-c)%p,-b,-b)
        def convert(R):
            x,y=R
            return ( (x-xq)*pow(u,-2,p) % p, (y-yq-s*(x-xq))*pow(u,-3,p) % p )
        P = (0,0)
        T,W=convert(T),convert(W)
        E2,independent = velu_codomain(E,P,T,N)
        expected = {velu_at(E,P,E.add(T,E.mul(j,W)),N) for j in range(N)}
        assert independent in expected and len(expected)==N
        rho = reference(E,N,b,1)[0]
        roots = [z for z in range(1,p) if pow(z,N,p)==rho]
        assert len(roots)==N
        observed=set()
        for beta in roots:
            fast_r,_,mom,last,_ = block_verify(E,N,b,min(isqrt(N),(N-3)//2),
                                               lambda r:beta)
            assert (fast_r,mom,last)==reference(E,N,b,beta)
            image=next_point(E,b,c,beta,mom,last)
            assert E2.contains(image) and has_exact_order(E2,image,N)
            observed.add(image)
        assert observed==expected
        total += len(roots)
    return total


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--degrees',nargs='+',type=int,
                        default=[5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,23,29,31,37,43,53,67,83,101,127,257])
    parser.add_argument('--curves',type=int,default=2)
    args = parser.parse_args()
    if args.curves < 1:
        parser.error('curve count must be positive')
    count = cases = giant_checks = sqrt_checks = 0
    for N in args.degrees:
        if N < 4:
            parser.error('degrees must be at least four')
        cap = max(1,(N-3)//2)
        sizes = sorted({1, min(2,cap), min(3,cap), min(isqrt(N),cap)})
        local = []
        for E,b,c,T in make_examples(N,args.curves):
            reps,blocks,sqrt_blocks=check_case(E,N,b,c,T,sizes)
            sqrt_checks += sqrt_blocks
            local.append(E.p)
            cases += reps
            giant_checks += blocks
            count += 1
        if len(local) != args.curves:
            raise RuntimeError(f'could not generate {args.curves} examples for N={N}')
        print(f'N={N:3d}  p={local}  block widths={sizes}')
    print(f'PASS: {count} curves, {cases} degree/field/width/root tests, '
          f'{giant_checks} interior block evaluations per moment, '
          f'{sqrt_checks} at the largest (sqrt-scale) widths.')
    print(f'PASS: two ordinary fixtures, all {ordinary_all_roots()} radical branches ' 
          'equal the independently computed distinguished cosets.')

if __name__ == '__main__':
    main()
