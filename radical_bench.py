"""Compare direct and blocked computation of the five radical-step moments.

Requires python-flint and Python >= 3.9.  Coordinates are on a Tate curve;
the output tuple is (rho, h[N-2], M1, M2, M11, M21, M111).
The timings include input-specific preprocessing and one root extraction.
Test fixture generation and the final constant-size quotient formulas are
outside the timed regions.  The fixture uses a prime degree and gcd(N,p-1)=1.
"""

from itertools import chain

import argparse
import json
import math
import random
import statistics
import time
from flint import fmpz, fmpz_mod_poly_ctx


class Curve:
    def __init__(self, p, a1, a2, a3, a4=0):
        self.p, self.a1, self.a2, self.a3, self.a4 = p, a1, a2, a3, a4

    def neg(self, pt):
        if pt is None:
            return None
        x, y = pt
        return x, (-y - self.a1 * x - self.a3) % self.p

    def chord(self, P, Q):
        x, y = P
        z, w = Q
        if x == z:
            num = 3 * x * x + 2 * self.a2 * x + self.a4 - self.a1 * y
            den = 2 * y + self.a1 * x + self.a3
        else:
            num, den = w - y, z - x
        slope = num * pow(den, -1, self.p) % self.p
        return slope, (y - slope * x) % self.p

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        if P[0] == Q[0] and (P[1] + Q[1] + self.a1 * P[0] + self.a3) % self.p == 0:
            return None
        slope, intercept = self.chord(P, Q)
        x = (slope * slope + self.a1 * slope - self.a2 - P[0] - Q[0]) % self.p
        return x, (-(slope + self.a1) * x - intercept - self.a3) % self.p

    def mul(self, k, P):
        R = None
        while k:
            if k % 2:
                R = self.add(R, P)
            P = self.add(P, P)
            k //= 2
        return R


def fixture(n, bits=31):
    """Transform a point on the supersingular y²=x³+x to pointed Tate form."""
    assert fmpz(n).is_prime() and n >= 11
    # Keep field size approximately fixed, to avoid changing arithmetic costs with n.
    k = (max(4, (1 << (bits - 1)) // n) // 4) * 4
    while not fmpz(k * n - 1).is_prime():
        k += 4
    p = k * n - 1
    source = Curve(p, 0, 0, 0, 1)
    rng = random.Random(n)
    while True:
        x = rng.randrange(p)
        r = (x * x * x + x) % p
        y = pow(r, (p + 1) // 4, p)
        if y * y % p == r:
            Q = source.mul(k, (x, y))
            if Q is not None:
                break
    x, y = Q
    assert source.mul(n, Q) is None
    slope, _ = source.chord(Q, Q)
    a2 = (3 * x - slope * slope) % p
    invu = a2 * pow(2 * y, -1, p) % p
    a2n = a2 * invu**2 % p
    curve = Curve(p, 2 * slope * invu % p, a2n, a2n)
    assert curve.mul(n, (0, 0)) is None
    return curve


def products(h, p, n, start, stop):
    """Sum moments on [start, stop), reading h through two overlap indices."""
    mom = [0] * 5
    for i in range(start, stop):
        a = h[i - start]
        mom[0] += a
        mom[1] += a * a
        if i < n - 2:
            b = h[i + 1 - start]
            mom[2] += a * b
            mom[3] += a * a * b
            if i < n - 3:
                mom[4] += a * b * h[i + 2 - start]
    return [t % p for t in mom]


def linear(E, n, *, select_alpha=None):
    """Independent affine reference, including a full walk through the orbit."""
    p = E.p
    P = (0, 0)
    Q = P
    u = 1
    xx = []
    for _ in range(2, n - 1):
        Q = E.add(Q, P)
        xx.append(Q[0])
        u = u * Q[0] % p
    rho = pow(u * E.a3**2, -1, p)
    alpha = (select_alpha(rho) if select_alpha is not None else
             -pow(rho, pow(n, -1, p - 1), p)) % p
    h = [alpha]
    for x in xx:
        h.append(h[-1] * alpha * x % p)
    return (rho, h[-1], *products(h, p, n, 1, n - 1))


def fast_linear(E, n):
    """Mirror half the x-orbit; batch-invert denominators and stream all moments."""
    # Differential xADD with fixed Tate point x(P)=0, followed by batch inversion.
    p = E.p
    prevx = (-E.a2) % p
    xx = [prevx]
    zz = [1]
    x = E.mul(3, (0, 0))[0]
    z = prevz = 1
    B = (-(E.a3**2)) % p
    for j in range(3, (n - 1) // 2 + 1):
        xx.append(x)
        zz.append(z)
        xn = B * ((x + E.a2 * z) % p) % p * z % p * prevz % p
        zn = x * x % p * prevx % p
        prevx, prevz, x, z = x, z, xn, zn
    pp = []
    acc = 1
    for t in zz:
        pp.append(acc)
        acc = acc * t % p
    inverse = pow(acc, -1, p)
    prod = 1
    for j in reversed(range(len(xx))):
        xx[j] = xx[j] * ((pp[j] * inverse) % p) % p
        inverse = inverse * zz[j] % p
        prod = prod * xx[j] % p
    rho = pow(E.a3**2 * (prod * prod % p), -1, p)
    alpha = -pow(rho, pow(n, -1, p - 1), p) % p
    h = alpha
    prev = 0
    m1 = h
    m2 = h * h % p
    m11 = m21 = m111 = 0
    for v in chain(xx, reversed(xx)):
        nxt = h * alpha % p * v % p
        pair = h * nxt % p
        m1 += nxt
        m2 += nxt * nxt
        m11 += pair
        m21 += h * pair
        m111 += prev * pair
        prev, h = h, nxt
    return (rho, h, *(t % p for t in (m1, m2, m11, m21, m111)))


def blocked(E, n, *, select_alpha=None):
    """Evaluate the five baby rational sums at giant points by multipoint evaluation."""
    p = E.p
    P = (0, 0)
    m = math.isqrt(n)
    heads = range(2 * m, n - m - 2, m)
    if not heads:
        return linear(E, n, select_alpha=select_alpha)
    pts = [None, P]
    for _ in range(2, 2 * m + 2):
        pts.append(E.add(pts[-1], P))
    last = heads[-1] + m
    giants = [pts[2 * m]]
    for _ in heads:
        giants.append(E.add(giants[-1], pts[m]))
    xx, yy = zip(*giants[:-1])
    # All non-tail scalar evaluations access O(sqrt(n)) points.
    # Normalize the original chord ratio at P before rationalizing.
    u, baby = 1, [None]
    for j in range(1, m + 2):
        u = u * pts[j + 1][0] % p
        s, t = E.chord(E.neg(P), E.neg(pts[j]))
        c = u * t * pow(pts[j + 1][0], -1, p) % p
        baby.append((c, s, t, pts[j][0]))
    # One baby function F_m advances the running radicand product by a full block.
    prefix_product = 1
    for point in pts[2 : 2 * m + 1]:
        prefix_product = prefix_product * point[0] % p
    uhead = [prefix_product]
    c, s, t, xj = baby[m]
    for x, y in zip(xx, yy):
        g = c * (y + (E.a1 + s) * x + E.a3 + t) * pow(x * (x - xj), -1, p) % p
        uhead.append(uhead[-1] * g % p)
    Q = giants[-1]
    tail = [Q[0]]
    uend = uhead[-1]
    for _ in range(last + 1, n - 1):
        Q = E.add(Q, P)
        tail.append(Q[0])
        uend = uend * Q[0] % p
    rho = pow(uend * E.a3**2, -1, p)
    alpha = (select_alpha(rho) if select_alpha is not None else
             -pow(rho, pow(n, -1, p - 1), p)) % p
    hheads = [
        u * pow(alpha, d, p) % p for u, d in zip(uhead, range(2 * m, last + 1, m))
    ]
    # The front and tail sections supply both boundary sums and shifted overlap.
    hfront = [alpha]
    for Q in pts[2 : 2 * m + 2]:
        hfront.append(hfront[-1] * alpha * Q[0] % p)
    htail = [hheads[-1]]
    for x in tail[1:]:
        htail.append(htail[-1] * alpha * x % p)
    f = products(hfront, p, n, 1, 2 * m)
    t = products(htail, p, n, last, n - 1)
    moments = [(a + b) % p for a, b in zip(f, t)]
    R = fmpz_mod_poly_ctx(p)
    zero, one = R([0]), R([1])
    y2_const = R([0, 0, E.a2, 1])
    y2_linear = R([-E.a3, -E.a1])

    # Each rational function is stored as (A(x) + y B(x)) / D(x).
    def multiply(a, b):
        A, B, D = a
        U, V, W = b
        bv = B * V
        return (A * U + bv * y2_const, A * V + B * U + bv * y2_linear, D * W)

    terms = [(one, zero, one)]
    aj = 1
    for c, s, t, xj in baby[1:]:
        aj = aj * alpha % p
        k = c * aj % p
        terms.append((R([k * (E.a3 + t), k * (E.a1 + s)]), R([k]), R([0, -xj, 1])))
    sq = [multiply(x, x) for x in terms[:m]]
    pair = [multiply(x, y) for x, y in zip(terms, terms[1:])]
    kernels = [
        terms[:m],
        sq,
        pair[:m],
        [multiply(a, b) for a, b in zip(sq, terms[1:])],
        [multiply(a, b) for a, b in zip(pair, terms[2:])],
    ]
    # Pairwise addition without gcd cancellation bounds construction by a product tree.
    for i, (row, power) in enumerate(zip(kernels, (1, 2, 2, 3, 3))):
        while len(row) > 1:
            row = [
                (a1 * d2 + a2 * d1, b1 * d2 + b2 * d1, d1 * d2)
                for (a1, b1, d1), (a2, b2, d2) in zip(row[::2], row[1::2])
            ] + (row[-1:] if len(row) % 2 else [])
        ca, cb, cd = (v.multipoint_evaluate(xx) for v in row[0])
        val = sum(
            (int(a) + int(b) * y) * pow(int(d), -1, p) * h**power
            for a, b, d, y, h in zip(ca, cb, cd, yy, hheads)
        )
        moments[i] = (moments[i] + val) % p
    return (rho, htail[-1], *moments)


def timed(target, E, n, k):
    times = []
    for _ in range(k):
        t = time.perf_counter()
        answer = target(E, n)
        times.append(time.perf_counter() - t)
    return statistics.median(times), answer


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("N", nargs="+", type=int)
    args.add_argument("--repeat", type=int, default=1)
    args.add_argument("--affine", action="store_true")
    args.add_argument("--bits", type=int, default=31)
    a = args.parse_args()
    for n in a.N:
        E = fixture(n, a.bits)
        t1, r1 = timed(linear if a.affine else fast_linear, E, n, a.repeat)
        if n <= 131101:
            assert linear(E, n) == r1
        t2, r2 = timed(blocked, E, n, a.repeat)
        print(
            json.dumps(
                dict(
                    n=n,
                    p=E.p,
                    t_linear=t1,
                    t_block=t2,
                    ratio=t1 / t2,
                    match=r1 == r2,
                    results=r1,
                )
            ),
            flush=True,
        )
        assert r1 == r2, (r1, r2)
