"""Baby-step/giant-step evaluation of the subgroup trace at O and S.
Generic long Weierstrass prime fields p>=5. No extension, factor search, or auxiliary points.
"""
from math import isqrt, comb
from fast_poly import PolyOps
from jet_chain import at_origin, compose, leading, power


def _baby_sum(E,U,babies,ops):
    # 1 + (A(x)+y*B(x))/((x-x_U)*D(x)).
    # Split off recurring factor x-x_U before building the sum tree.
    p = E.p
    layer = []
    for V,c in babies:
        if V == U:
            layer.append(([c],[0],[1]))
            continue
        slope = E.slope(U,E.neg(V))
        layer.append(([(c*(E.a3+U[1]-slope*U[0]))%p,c*(E.a1+slope)%p],
                      [c],[(-V[0])%p,1]))
    while len(layer)>1:
        merged=[]
        for j in range(0,len(layer)-1,2):
            a,b,d = layer[j]
            u,v,w = layer[j+1]
            merged.append((ops.add(ops.mul(a,w),ops.mul(u,d)),
                           ops.add(ops.mul(b,w),ops.mul(v,d)),ops.mul(d,w)))
        if len(layer)%2:
            merged.append(layer[-1])
        layer=merged
    a,b,d=layer[0]
    d=ops.mul([(-U[0])%p,1],d)
    return ops.add(a,d),b,d


def _jets(E,polys,points,ops):
    """Ordinary invariant derivatives up to order 2 at finite regular points."""
    p=E.p
    family=[]
    for f in polys:
        df=ops.derivative(f)
        family.extend([f,df,ops.derivative(df)])
    values=ops.evaluate_many(family,[X[0] for X in points])
    results={}
    for i,X in enumerate(points):
        x,y=X
        dx=(2*y+E.a1*x+E.a3)%p
        dy=(3*x*x+2*E.a2*x+E.a4-E.a1*y)%p
        ddx=(2*dy+E.a1*dx)%p
        ddy=((6*x+2*E.a2)*dx-E.a1*dy)%p
        def triple(start):
            f,df,ddf=(values[j][i] for j in range(start,start+3))
            return f,df*dx%p,(ddf*dx*dx+df*ddx)%p
        a,a1,a2=triple(0)
        b,b1,b2=triple(3)
        d,d1,d2=triple(6)
        if not d:
            results[X]=None
            continue
        f=E.div(a+y*b,d)
        f1=E.div(a1+dy*b+y*b1-d1*f,d)
        f2=E.div(a2+ddy*b+2*dy*b1+y*b2-2*d1*f1-d2*f,d)
        results[X]=(f,f1,f2)
    return results


def subgroup_trace(E,S,U,scalar,n,d):
    """Return kernel generator V, the three invariant derivatives of G at O, and G(S) if needed."""
    k=n//d
    one=power(E,U,(S,scalar),k)
    V=one[0]
    p=E.p
    jet=[0,0,0]
    at_s=1
    def point_value(term):
        X,c=term
        order,v=leading(E,U,X,S)
        assert order>=0
        return c*v%p if order==0 else 0
    def add_direct(term):
        nonlocal at_s
        X,c=term
        for i,v in enumerate(at_origin(E,U,X,c)):
            jet[i]=(jet[i]+v)%p
        if k>1:
            at_s=(at_s+point_value(term))%p
    m=isqrt(d)
    if m<3:
        term=one
        for j in range(1,d):
            add_direct(term)
            if j+1<d:
                term=compose(E,U,term,one)
        return V,jet,at_s

    babies=[]
    term=one
    for j in range(1,m):
        babies.append(term)
        add_direct(term)
        term=compose(E,U,term,one)
    stride=term
    ops=PolyOps(p)
    polys=_baby_sum(E,U,babies,ops)
    heads=[]
    term=stride
    for h in range(m,d,m):
        heads.append((h,term))
        if h+m<d:
            term=compose(E,U,term,stride)
    points=[v[0] for h,v in heads if h+m<=d]
    if k>1:
        points += [E.add(S,X) for X in points]
    assert all(X is not None for X in points)
    vals=_jets(E,polys,points,ops) if points else {}
    for h,term in heads:
        head,c=term
        full=h+m<=d
        t0=vals.get(head)
        ts=vals.get(E.add(S,head)) if k>1 else (0,0,0)
        if full and t0 is not None and ts is not None:
            # B_h(O)=0, so only two derivatives of the large rational sum are needed.
            ds=(0,*at_origin(E,U,head,c))
            for j in (1,2,3):
                contribution=sum(comb(j,l)*ds[l]*t0[j-l] for l in range(1,j+1))
                jet[j-1]=(jet[j-1]+contribution)%p
            if k>1:
                at_s=(at_s+point_value(term)*ts[0])%p
        else:
            for offset in range(min(m,d-h)):
                add_direct(term)
                if offset+1<min(m,d-h):
                    term=compose(E,U,term,one)
    return V,jet,at_s
