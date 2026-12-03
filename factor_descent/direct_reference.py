"""Termwise reference formulas and trial division for small test instances."""

def split(n):
    factors = []
    d = 2
    while d*d <= n:
        while n % d == 0:
            factors.append(d)
            n //= d
        d += 1
    return factors+([n] if n>1 else [])


def five_sum(b,c,N,alpha,xs,p):
    def inv(value):
        return pow(value % p, -1, p)
    h=[];w=1
    for i in range(1,N-1):
        w=w*alpha*(1 if i==1 else xs[i])%p
        h.append(w)
    A=inv(alpha);a1=1-c
    s1=b*sum(h);s2=b*A*sum(v*w for v,w in zip(h,h[1:]))-b*h[-1]
    s3=A**3*sum(v*w*z for v,w,z in zip(h,h[1:],h[2:]))-A**2*h[-1]**2-A*h[-1]
    s11=b*b*sum(v*v for v in h);s12=b*b*A*sum(v*v*w for v,w in zip(h,h[1:]))
    u=(1+3*s1-s3)%p;s=(2*s1-s2)%p
    r=((s1+s2)*(1-s3)+3*inv(2)*(s1*s1-s11)-s12)%p
    t=((u*(3*r-b-a1*s-s*s)+b-a1*r)*inv(2))%p
    return (u,r,s,t),((b+(1-c)*s+s*s-3*r)*inv(u*u)%p,(1-(1-c+2*s)*inv(u))%p)



def reference(E,b,c,alpha,N):
    P=(0,0)
    h=[1,alpha]
    for i in range(2,N-1):
        h.append(h[-1]*alpha*E.mul(P,i)[0] % E.p)
    S1=b*sum(h[1:])
    S2=E.div(b*sum(x*y for x,y in zip(h[1:],h[2:])),alpha)-b*h[-1]
    S11=b*b*sum(x*x for x in h[1:])
    S3=E.div(sum(x*y*z for x,y,z in zip(h[1:],h[2:],h[3:])),alpha**3)-E.div(h[-1]**2,alpha**2)-E.div(h[-1],alpha)
    S12=E.div(b*b*sum(x*x*y for x,y in zip(h[1:],h[2:])),alpha)
    u=1+3*S1-S3
    s=2*S1-S2
    r=((S1+S2)*(1-S3)+E.div(3*(S1**2-S11),2)-S12) % E.p
    t=E.div(u*(3*r-b-(1-c)*s-s*s)+b-(1-c)*r,2)
    return r,t
