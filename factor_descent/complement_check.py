"""Independent small-field check of the complementary-degree radical step.

The test enumerates finite groups to get kernel points. This simple test harness
is not the point-sampling algorithm used for the asymptotic runtime bound.
Curves are short Weierstrass over F_p, p = 3 mod 4. A quadratic twist uses
(A,-B), with anti-rational x-coordinates on E obtained by negating twist x.
"""
from collections import Counter
from math import gcd, isqrt


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def points(curve, p):
    a, b = curve
    squares = {}
    for y in range(p):
        squares.setdefault(y * y % p, []).append(y)
    return [None] + [(x, y) for x in range(p)
                     for y in squares.get((x**3 + a * x + b) % p, [])]


def add(P, Q, curve, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    s = ((3*x*x + curve[0]) * pow(2*y, -1, p) if P == Q else
         (v-y) * pow(u-x, -1, p)) % p
    X = (s*s-x-u) % p
    return X, (s*(x-X)-y) % p


def mul(n, P, curve, p):
    result = None
    while n:
        if n & 1:
            result = add(result, P, curve, p)
        P = add(P, P, curve, p)
        n >>= 1
    return result


def twist(curve, p):
    return curve[0], -curve[1] % p


def group_kernel_x(P, L, curve, p, anti):
    reps = [mul(k, P, curve, p) for k in range(1, L//2+1)]
    return [((-x if anti else x) % p, y == 0) for x, y in reps]


def velu(curve, kernel_x, p):
    a, b = curve
    terms = []
    for x, order_two in kernel_x:
        t = (3*x*x+a) * (1 if order_two else 2)
        u = 4*(x**3+a*x+b)
        terms.append((x, t % p, u % p))
    target = ((a-5*sum(t for x,t,u in terms)) % p,
              (b-7*sum(u+x*t for x,t,u in terms)) % p)

    def push(P):
        if P is None or any(P[0] == x for x,t,u in terms):
            return None
        x, y = P
        X, deriv = x, 1
        for v, t, u in terms:
            inv = pow(x-v, -1, p)
            X += t*inv+u*inv**2
            deriv -= t*inv**2+2*u*inv**3
        return X % p, (y*deriv) % p
    return target, push


def scale_point(P, u, p):
    return None if P is None else (u*u*P[0] % p, u**3*P[1] % p)


def scale_curve(curve, u, p):
    return curve[0]*u**4 % p, curve[1]*u**6 % p


def complementary(curve, P, p, L, d):
    D = twist(curve, p)
    # The twist group is ker(1+pi). Keep precisely the d-primary part.
    kernel = {Q for Q in points(D, p) if mul(d,Q,D,p) is None}
    assert len(kernel) == d
    two_rank = sum(mul(2,Q,D,p) is None for Q in kernel)
    R = mul(pow(2,-1,L),P,curve,p)
    stages = []
    while len(kernel) > 1:
        r = next(r for r in range(2,len(kernel)+1) if len(kernel) % r == 0)
        T = next(Q for Q in kernel if Q is not None and mul(r,Q,D,p) is None)
        a = group_kernel_x(T,r,D,p,anti=True)
        at = group_kernel_x(T,r,D,p,anti=False)
        curve, push = velu(curve,a,p)
        D, push_twist = velu(D,at,p)
        assert twist(curve,p) == D
        R = push(R)
        prev = len(kernel)
        kernel = {push_twist(Q) for Q in kernel}
        assert len(kernel)*r == prev
        stages.append(r)
    return scale_curve(curve,L,p), scale_point(R,L,p), stages, two_rank


def verify(curve, P, p, L, d):
    E2, R, stages, two_rank = complementary(curve,P,p,L,d)
    direct,_ = velu(curve,group_kernel_x(P,L,curve,p,anti=False),p)
    assert direct == E2
    D2 = twist(E2,p)
    T2 = next(Q for Q in points(D2,p) if Q is not None and mul(L,Q,D2,p) is None)
    E3, dual0 = velu(E2,group_kernel_x(T2,L,D2,p,anti=True),p)
    u = pow(L,-1,p)
    assert scale_curve(E3,u,p) == curve
    assert scale_point(dual0(R),u,p) == P
    assert mul(L,R,E2,p) is None
    return tuple(stages), two_rank


def run():
    counts=Counter()
    total=0
    fixture=None
    fields=set()
    for d in [4,8,12,16,20,24,28,36]:
        for L in [5,7,11,13,17,19,23,29,31]:
            p=L*d-1
            if not prime(p) or gcd(L,d)!=1:
                continue
            fields.add(p)
            tested=0
            for a in range(1,16):
                for b in range(8):
                    E=(a,b)
                    if (4*a**3+27*b*b)%p==0:
                        continue
                    group=points(E,p)
                    if len(group)!=p+1:
                        continue
                    P=next(Q for Q in group if Q is not None and mul(L,Q,E,p) is None)
                    stages,rank=verify(E,P,p,L,d)
                    counts[(stages,rank)]+=1
                    tested+=1
                    total+=1
                    if fixture is None and b and len(set(stages))>1:
                        result=complementary(E,P,p,L,d)
                        fixture=(p,L,d,E,P,result[:2])
                    if tested>=4:
                        break
                if tested>=4:
                    break
    print('Verified cases:',total,'Distinct prime fields:',len(fields))
    print('Stage degrees and rational twist 2-torsion sizes:',sorted(counts.items()))
    print('Example (p, ell, d, E, P, (target, chosen point)):',fixture)


if __name__=='__main__':
    run()
