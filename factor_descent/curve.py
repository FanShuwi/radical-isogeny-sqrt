"""Long Weierstrass group arithmetic over a prime field, with None as the identity."""

from dataclasses import dataclass
from functools import cached_property, lru_cache

O = None


@dataclass(frozen=True)
class Curve:
    p: int
    a1: int
    a2: int
    a3: int
    a4: int = 0
    a6: int = 0

    def div(self, n, d):
        if d % self.p == 0:
            raise ZeroDivisionError
        return n * pow(d, -1, self.p) % self.p

    def neg(self, q):
        if q is O:
            return O
        x, y = q
        return (x, (-self.a1*x-self.a3-y) % self.p)

    def slope(self, q, r):
        x, y = q
        if q == r:
            return self.div(3*x*x+2*self.a2*x+self.a4-self.a1*y,
                            2*y+self.a1*x+self.a3)
        return self.div(r[1]-y, r[0]-x)

    @lru_cache(maxsize=50000)
    def add(self, q, r):
        if q is O:
            return r
        if r is O:
            return q
        if self.neg(q) == r:
            return O
        slope = self.slope(q, r)
        x, y = q
        xx = (slope**2+self.a1*slope-self.a2-x-r[0]) % self.p
        return xx, (-slope*(xx-x)-y-self.a1*xx-self.a3) % self.p

    def mul(self, q, k):
        out = O
        while k:
            if k % 2:
                out = self.add(out, q)
            q = self.add(q, q)
            k //= 2
        return out

    def chord(self, q, r, t):
        if q is O or r is O:
            return 1
        if t is O:
            raise ZeroDivisionError
        if q == self.neg(r):
            return (t[0]-q[0]) % self.p
        s = self.slope(q, r)
        return self.div(t[1]-q[1]-s*(t[0]-q[0]), t[0]-self.add(q,r)[0])

    @cached_property
    def points(self):
        p = self.p
        roots = {}
        for y in range(p):
            roots.setdefault(y*y % p, []).append(y)
        out = [O]
        for x in range(p):
            d = ((self.a1*x+self.a3)**2+4*(x**3+self.a2*x*x+self.a4*x+self.a6)) % p
            for w in roots.get(d, []):
                out.append((x, self.div(w-self.a1*x-self.a3,2)))
        return out

    def nonsingular(self):
        a,b,c,d,e=self.a1,self.a2,self.a3,self.a4,self.a6
        f=a*a+4*b; g=a*c+2*d; h=c*c+4*e
        i=a*a*e+4*b*e-a*c*d+b*c*c-d*d
        return (-f*f*i-8*g**3-27*h*h+9*f*g*h) % self.p != 0
