#!/usr/bin/env python3
"""Compute the normalized Velu quotient and a distinguished point over F_p.

Dependencies: Python >= 3.9, python-flint, and the adjacent radical_bench.py.
Examples:
    python radical_step.py 2907043 2494072 2881900 47
    python radical_step.py --self-test     # also needs radical_verify.py

The change (u,r,s,t) maps the next Tate curve to the normalized quotient by
x = u² X + r, y = u³ Y + s u² X + t.  All output coordinates lie in F_p.
"""
import argparse
import json
from math import gcd

from flint import fmpz
from radical_bench import Curve, blocked


def _check_input(p, b, c, n):
    if n < 4 or p <= 2 or not fmpz(p).is_prime() or n % p == 0:
        raise ValueError("require a prime p > 2 and N >= 4 coprime to p")
    a1, a2, a3 = (1-c) % p, -b % p, -b % p
    b2, b4, b6, b8 = a1*a1+4*a2, a1*a3, a3*a3, a2*a3*a3
    if (-b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6) % p == 0:
        raise ValueError("singular Tate curve")
    E = Curve(p,a1,a2,a3)
    P = (0,0)
    if E.mul(n,P) is not None:
        raise ValueError("(0,0) is not killed by N")
    # Factorization is optional input validation, outside the promised-instance bound.
    for q,_ in fmpz(n).factor():
        if E.mul(n//int(q),P) is None:
            raise ValueError("(0,0) does not have exact order N")
    return E


def radical_step(p, b, c, n, *, alpha=None, choose_root=None, validate=True):
    """Return the entire pointed radical step on y²+(1-c)xy-by=x³-bx².

    With gcd(N,p-1)=1 the root selection is automatic. In other cases supply
    alpha or a function choose_root(signed_radicand, N, p) returning an F_p
    residue whose Nth power equals the signed radicand. A supplied root is
    always verified. Set validate=False only on inputs already checked for
    smoothness, field characteristic and exact order. General-N validation
    factors N, independently of the field-operation bound for the core.
    """
    if alpha is not None and choose_root is not None:
        raise ValueError("supply only one of alpha and choose_root")
    if p <= 2:
        raise ValueError("require a prime p > 2")
    b,c = b % p,c % p
    E = _check_input(p,b,c,n) if validate else Curve(p,(1-c)%p,-b%p,-b%p)
    selected = None
    def select(rho):
        nonlocal selected
        z = -rho % p
        if alpha is not None:
            selected = int(alpha) % p
        elif choose_root is not None:
            selected = int(choose_root(z,n,p)) % p
        elif gcd(n,p-1) == 1:
            selected = pow(z,pow(n,-1,p-1),p)
        else:
            raise ValueError(f"choose an F_p branch with --alpha A satisfying A^{n} = {z} mod {p}")
        if pow(selected,n,p) != z:
            raise ValueError(f"selected alpha does not satisfy alpha^{n} = {z} mod {p}")
        return selected

    rho,last,m1,m2,m11,m21,m111 = blocked(E,n,select_alpha=select)
    ai = pow(selected,-1,p)
    half = pow(2,-1,p)
    S1,S11 = b*m1 % p,b*b*m2 % p
    S2,S12 = (b*ai*m11-b*last) % p,b*b*ai*m21 % p
    S3 = (ai**3*m111-ai**2*last**2-ai*last) % p
    u,s = (1+3*S1-S3) % p,(2*S1-S2) % p
    r = ((S1+S2)*(1-S3)+3*half*(S1*S1-S11)-S12) % p
    a1,a2,a3 = E.a1,E.a2,E.a3
    t = half*(u*(3*r-b-a1*s-s*s)+b-a1*r) % p
    ui = pow(u,-1,p)
    bn = (b+a1*s+s*s-3*r)*ui**2 % p
    cn = (1-(a1+2*s)*ui) % p
    # Velu preserves a1, a2 and a3. Recover a4 and a6 by expanding the
    # change from the next pointed model, where both of these coefficients vanish.
    a4 = (s*a3-2*r*a2+(t+r*s)*a1-3*r*r+2*s*t) % p
    a6 = (t*t+t*a3+r*t*a1-r*a4-r*r*a2-r**3) % p
    return dict(p=p,N=n,quotient=[a1,a2,a3,a4,a6],point=[r,t],
                next_tate=dict(b=bn,c=cn),change=dict(u=u,r=r,s=s,t=t),
                signed_radicand=-rho % p,alpha=selected)


def self_test():
    """Compare a two-step chain with Velu evaluation on a known division tower."""
    from radical_verify import Curve as CheckCurve, velu_at, velu_codomain
    p,b,c,n = 2907043,2494072,2881900,47
    P = (0,0)
    T = (2516094,636028)     # T has order 47³ on this Tate curve.
    E = CheckCurve(p,(1-c)%p,-b%p,-b%p)
    assert E.contains(T) and E.mul(n*n,T)==P and E.mul(n,P) is None
    outputs = []
    for depth in range(2):
        result = radical_step(p,b,c,n)
        outputs.append(result)
        preimage = E.mul(n,T) if depth==0 else T
        assert E.mul(n,preimage)==P
        quotient, point = velu_codomain(E,P,preimage,n)
        assert list(point)==result['point']
        assert [quotient.a1,quotient.a2,quotient.a3,quotient.a4,quotient.a6]==result['quotient']
        u,r,s,t = (result['change'][k] for k in ('u','r','s','t'))
        ai,bi,ci,di,ei = result['quotient']
        b,c = result['next_tate']['b'],result['next_tate']['c']
        coeffs = [
            (ai+2*s)*pow(u,-1,p), (bi-s*ai+3*r-s*s)*pow(u,-2,p),
            (ci+r*ai+2*t)*pow(u,-3,p),
            (di-s*ci+2*r*bi-(t+r*s)*ai+3*r*r-2*s*t)*pow(u,-4,p),
            (ei+r*di+r*r*bi+r**3-t*ci-r*t*ai-t*t)*pow(u,-6,p),
        ]
        assert [a%p for a in coeffs]==[(1-c)%p,-b%p,-b%p,0,0]
        if depth==0:
            x,y = velu_at(E,P,T,n)
            T = ((x-r)*pow(u,-2,p)%p,(y-t-s*(x-r))*pow(u,-3,p)%p)
            E = CheckCurve(p,(1-c)%p,-b%p,-b%p)
            assert E.contains(T)
    return outputs


def verify_branches():
    """Check the FLINT caller on even/odd, prime/composite, and different roots."""
    from radical_verify import (make_examples, next_point, reference,
                                image_of_other_two_torsion, velu_codomain)
    count = 0
    for n in (4,5,6,7,8,9,10,12,14,15,16,18,23,35,47,64,81,127,257,509,1009,1024):
        for E,b,c,T in make_examples(n,1):
            p = E.p
            rho = reference(E,n,b,1)[0]
            signed = -rho % p
            if n%2:
                roots = [pow(signed,pow(n,-1,p-1),p)]
            else:
                odd = (p-1)//2
                square = pow(signed,pow(n//2,-1,odd),p)
                a = pow(square,(p+1)//4,p)
                roots = [a,-a%p]
            qc,base = velu_codomain(E,(0,0),T,n)
            expected = {base}
            if n%2 == 0:
                expected.add(qc.add(base,image_of_other_two_torsion(E,n)))
            seen = set()
            for a in roots:
                result = radical_step(p,b,c,n,alpha=a)
                rho2,mom,last = reference(E,n,b,-a%p)
                assert rho2==rho and result['signed_radicand']==signed
                point = tuple(result['point'])
                assert point==next_point(E,b,c,-a%p,mom,last)
                assert result['quotient']==[v % p for v in (qc.a1,qc.a2,qc.a3,qc.a4,qc.a6)]
                seen.add(point)
                count += 1
            assert seen==expected

    # Two ordinary fixtures with all roots over the base field.
    from radical_verify import Curve as CheckCurve, has_exact_order, velu_at
    for n,p,a,d,T,W in [(5,131,2,111,(1,30),(2,56)),(7,337,5,90,(1,38),(8,110))]:
        E = CheckCurve(p,0,0,0,a,d)
        P = E.mul(n,T)
        s = E.slope(P,P)
        x0,y0 = P
        dx = (E.mul(2,P)[0]-x0)%p
        u = -2*y0*pow(dx,-1,p)%p
        b,c = dx*pow(u,-2,p)%p,(1-2*s*pow(u,-1,p))%p
        def to_tate(Q):
            return ((Q[0]-x0)*pow(u,-2,p)%p,(Q[1]-y0-s*(Q[0]-x0))*pow(u,-3,p)%p)
        T,W = to_tate(T),to_tate(W)
        E = CheckCurve(p,(1-c)%p,-b%p,-b%p)
        assert has_exact_order(E,T,n*n) and has_exact_order(E,W,n)
        expected = {velu_at(E,(0,0),E.add(T,E.mul(j,W)),n) for j in range(n)}
        signed = -reference(E,n,b,1)[0] % p
        branches = [r for r in range(p) if pow(r,n,p)==signed]
        seen = set()
        for root in branches:
            result = radical_step(p,b,c,n,choose_root=lambda z,n,p: root)
            seen.add(tuple(result['point']))
            count += 1
        assert len(expected)==n and seen==expected
    return count


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('inputs',metavar='INTEGER',nargs='*',type=int,
                    help='p b c N, in that order')
    ap.add_argument('--alpha',type=int,help='choose an F_p root of the signed radicand')
    ap.add_argument('--self-test',action='store_true',help='verify a two-step order-47 chain')
    args = ap.parse_args()
    if args.self_test:
        if args.inputs or args.alpha is not None:
            ap.error('--self-test takes no input parameters')
        print(json.dumps({'verified_steps':self_test(), 'independent_branch_tests':verify_branches()},indent=2))
        return
    if len(args.inputs)!=4:
        ap.error('specify p b c N, or --self-test')
    try:
        result = radical_step(*args.inputs,alpha=args.alpha)
    except ValueError as exc:
        ap.error(str(exc))
    print(json.dumps(result,indent=2))

if __name__ == '__main__':
    main()
