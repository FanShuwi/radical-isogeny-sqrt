"""Cross-check several ordinary curves, including every labelled root for N=143 and 1073.
The curves are degree-two quotients of y^2=x^3+x over primes congruent to 1 mod 4,
using a kernel with nonzero abscissa. Their short models have A=11 and B nonzero.
"""
from radical_fast import full_step,radicand
from curve import Curve
from direct_reference import five_sum

FIXTURES=[
 (15053817637,7786318657,10110797643,11,13,7490815,6913859295),
 (763521676554817,627120771554183,264925462158666,29,37,1000868040308,576892460136019),
 (94867927459082576101,57417076803631339819,25693918792919393979,101,103,5598589935912493,8388091731730327848)
]

if __name__=='__main__':
    for p,b,c,l,r,alpha,zeta in FIXTURES:
        n=l*r
        E=Curve(p,(1-c)%p,-b%p,-b%p)
        P=(0,0)
        assert pow(zeta,n,p)==1 and pow(zeta,l,p)!=1 and pow(zeta,r,p)!=1
        assert pow(alpha,n,p)==radicand(b,c,p,n)
        xs=[None]
        for j in range(1,n):
            xs.append(P[0]); P=E.add(P,(0,0))
        assert P is None
        indices=range(n) if n<=1073 else sorted({0,1,l,r,n//2,n-2,n-1})
        seen=set()
        for k in indices:
            a=alpha*pow(zeta,k,p)%p
            u=full_step(b,c,p,[l,r],a)
            v=full_step(b,c,p,[r,l],a)
            assert u==v
            change,tate=five_sum(b,c,n,a,xs,p)
            assert u['change']==change and u['tate']==tate and u['alpha']==a
            seen.add(u['point'])
        assert len(seen)==len(indices)
        print(f"ordinary N={l}*{r}={n}: {len(indices)} distinct labelled roots and points, both orders and direct formula agree",flush=True)
