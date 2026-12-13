"""Two read-only checks of the synthetic inert descent examples in §7.

Usage: python3 -I -S -B inert-vector-crosscheck.py inert-first-descent.zip

The input is the unchanged archive with the hash below. Only three JSON files
are read. No optional packages or code from the archive are imported.
This checks the three relative trace contributions in the 271 example and
the stored homogeneous circuit, offsets, sections and labels in the 307
surface example. It does not construct the circuit or measure complexity.
"""
import hashlib
import io
import json
import random
import sys
from pathlib import Path
from zipfile import ZipFile

EXPECTED = '0776f5b991ffa24748f05d31eb0acbcd53e8a540d681b27233814a87139ea186'


def get(name):
    return json.loads(archive.read('inert-first-descent/vectors/' + name + '.json'))


def start(name, cc, dd):
    global p, d, N, rel0, rel1, one, zero, E, C, P, H
    H = get(name)
    p, d, N = (H['p'], H['d'], H['ell'])
    rel0, rel1 = (cc, dd)
    one, zero = (F(1), F(0))
    E, C, P = [tuple(map(F, H[k])) for k in ('E_short', 'C_short', 'P_short')]
    assert ison(E, P) and mul(E, N, P) == None

# Kronecker packing. Each slot holds a sum of up to 784 products.
WIDTH = 144
MASK = (1 << WIDTH) - 1

class F:
    """Power-basis element with z^d = rel0 + rel1*z, using the active vector field."""
    __slots__ = ('v', 'pack')

    def __init__(s, a):
        if isinstance(a, int):
            s.v = (a % p,) + (0,) * (d - 1)
        else:
            s.v = tuple((b % p for b in a))
        assert len(s.v) == d
        s.pack = sum((k << WIDTH * j for j, k in enumerate(s.v)))

    @classmethod
    def unpack(cls, t):
        return F((t >> i * WIDTH & MASK for i in range(d)))

    def __eq__(s, z):
        if isinstance(z, int):
            return s.pack == z % p
        return s.pack == z.pack

    def __add__(s, z):
        if isinstance(z, int):
            z = F(z)
        return F((a + b for a, b in zip(s.v, z.v)))
    __radd__ = __add__

    def __neg__(s):
        return F((-a for a in s.v))

    def __sub__(s, z):
        return s + -z

    def __rsub__(s, z):
        return -s + z

    def __mul__(s, z):
        if isinstance(z, int):
            return F((a * z for a in s.v))
        t = s.pack * z.pack
        v = [t >> j * WIDTH & MASK for j in range(2 * d - 1)]
        for i in range(d - 1):
            v[i] += rel0 * v[d + i]
            v[i + 1] += rel1 * v[d + i]
        return F(v[:d])
    __rmul__ = __mul__

    def __pow__(s, j):
        if j < 0:
            return s.inv() ** (-j)
        if j == 0:
            return one
        r = s
        for b in bin(j)[3:]:
            r = r * r
            if b == '1':
                r = r * s
        return r

    def inv(s):
        if s.pack == 0:
            raise ZeroDivisionError
        if s.pack < p:
            return F(pow(s.pack, -1, p))
        vs = [s.v]
        for i in range(1, d):
            l = vs[-1]
            vs.append((l[-1] * rel0 % p, (l[0] + rel1 * l[-1]) % p) + l[1:-1])
        m = [list(row) + [int(i == 0)] for i, row in enumerate(zip(*vs))]
        for i in range(d):
            k = next((k for k in range(i, d) if m[k][i]))
            m[i], m[k] = (m[k], m[i])
            inv = pow(m[i][i], -1, p)
            m[i] = [x * inv % p for x in m[i]]
            for j in range(d):
                if j != i and m[j][i]:
                    v = m[j][i]
                    m[j] = [(x - v * y) % p for x, y in zip(m[j], m[i])]
        r = F((a[-1] for a in m))
        assert r * s == 1
        return r

    def __truediv__(s, z):
        return s * (F(z).inv() if isinstance(z, int) else z.inv())

def ison(E, R):
    if R is None:
        return True
    x, y = R
    return y * y == x ** 3 + E[0] * x + E[1]

def minus(R):
    return None if not R else (R[0], -R[1])

def step(E, L, R, Z=None):
    if L == None:
        return (R, one)
    if R == None:
        return (L, one)
    x, y = L
    u, v = R
    if x == u and y == -v:
        return (None, Z[0] - x if Z else one)
    m = (3 * x * x + E[0]) / (2 * y) if x == u else (v - y) / (u - x)
    w = m * m - x - u
    return ((w, m * (x - w) - y), (y + m * (Z[0] - x) - Z[1]) / (Z[0] - w) if Z else one)

def add(E, L, R):
    return step(E, L, R)[0]

def mul(E, n, R):
    if n < 0:
        return mul(E, -n, minus(R))
    S = None
    for b in bin(n)[2:]:
        S = add(E, S, S)
        if b == '1':
            S = add(E, S, R)
    return S

def audit_271():
    start('ell271', -24, -1)
    u = F(H['aux_embedding'])
    assert u ** 3 == 3 and u ** p != u and (u ** p ** 3 == u)
    lift = lambda v: v[0] + u * (v[1] + u * v[2])
    rng = random.Random(471 + N)
    ids = set()
    idx = []
    blocks = trials = 0
    while len(ids) < (N - 1) // d:
        b = rng.randrange(1, N)
        trials += 1
        found = False
        for j in [1, 2, 3, 5, 7]:
            h = pow(b * j, d, N)
            if h in ids:
                continue
            ids.add(h)
            idx.append(b * j % N)
            found = True
        blocks += int(found)
    assert (trials, blocks, len(idx)) == (9, 7, 18)
    curve = [None, P]
    for j in range(2, N):
        curve.append(add(E, P, curve[-1]))
    lam = H['lambda_mod_ell']
    assert (P[0] ** p, P[1] ** p) == curve[lam]
    # Hold the auxiliary field fixed and sort embedding indices modulo three.
    orbits = [[curve[i * pow(lam, j, N) % N][0] for i in idx] for j in range(d)]
    assert sorted([i * pow(lam, j, N) % N for i in idx for j in range(d)]) == list(range(1, N))
    A, B = E
    data = [[(x, 3 * x * x + A, 2 * (x ** 3 + A * x + B)) for x in arr] for arr in orbits]
    assert C == (A - 5 * sum((t for xs in data for x, t, _ in xs)), B - 7 * sum((t * x + v for xs in data for x, t, v in xs)))
    for n, (raw, im) in enumerate(zip(H['crt_preimages'], H['crt_images'])):
        W = tuple(map(lift, raw))
        Wim = tuple(map(lift, im))
        assert ison(E, W) and ison(C, Wim) and (not mul(E, H['auxiliary'][n // 2], W))
        w, y = W
        S = [zero] * 3
        T = [zero] * 3
        for j, terms in enumerate(data):
            for x, t, v in terms:
                den = (w - x).inv()
                S[j % 3] += den * (t + v * den)
                T[j % 3] -= den * den * (t + 2 * v * den)
        assert (w + sum(S), y * (one + sum(T))) == Wim
        if n == 0:
            assert w + S[0] == F(H['naive_x_in_K']) and w + sum(S) == F(H['true_x_in_K']) and (3 * S[0] != sum(S))
            print('271: first x constant terms single component, 3x, full:', [(w + r).v[0] for r in [S[0], 3 * S[0], sum(S)]])
    print('271: all 6 signed images + short quotient verified, three components enumerated separately.')

def audit_surface307():
    start('surface307', 2, 0)
    chain = get('circuit307')
    assert len(chain) == 3 and 784 * (p - 1) ** 2 < 1 << WIDTH
    B0, U = [tuple(map(F, H[k])) for k in ('B0_short', 'U_short')]
    assert ison(C, B0) and ison(C, U) and (not mul(C, N, B0)) and (not mul(C, N, U))

    def vec(T):
        if T is None:
            return (zero, zero, zero, one)
        return (one, *T, T[0] * T[0])

    def seg(L, R):
        return [a * b for a in vec(L) for b in vec(R)]

    def lin(A, vs):
        sz = len(vs)
        ints = [v.pack for v in vs]
        return [F.unpack(sum((k * x for k, x in zip(A[j:j + sz], ints)))) for j in range(0, len(A), sz)]

    def app(L, R):
        """Apply the stored matrices without normalizing at intermediate layers."""
        v = seg(L, R)
        for a, b in chain:
            v = lin(b, [z ** 7 for z in lin(a, v)])
        return v

    def check(L, R, L1, R1):
        q = app(L, R)
        w = seg(L1, R1)
        k = next((i for i, v in enumerate(w) if v != 0))
        assert q[k] != 0 and all((q[i] * w[k] == w[i] * q[k] for i in range(16)))
    check(P, None, mul(E, 6, P), None)
    check(None, B0, minus(P), mul(C, 6, B0))
    check(None, U, None, mul(C, 6, U))
    for pre, im in zip(H['source_aux'], H['image_aux']):
        T, W = (tuple(map(F, pre)), tuple(map(F, im)))
        check(T, None, mul(E, 6, T), W)
    print('307: circuit verified on kernel, two dual tests and', len(H['source_aux']), 'signed interpolation points.', flush=True)
    M = 343
    v = mul(E, pow(M, -1, N), P)

    def mill(Z):
        A = minus(v)
        R = A
        h = one
        for b in bin(M)[3:]:
            R, l = step(E, R, R, Z)
            h = h * h * l
            if b == '1':
                R, l = step(E, R, A, Z)
                h *= l
        assert R == minus(P) and h != 0
        return h

    def ratio(pair, a, b):
        """Use (x_E^2+a) times 1 on the target and 1 times (x_C^2+b) on the source."""
        Q, s = pair
        return (Q[12] + a * Q[0]) / (s[3] + b * s[0]) ** M

    def evalpair(X, Y):
        return (app(X, Y), seg(X, Y))

    def points():
        for i in range(3, 60):
            y = F(i) ** 3 + E[0] * i + E[1]
            assert y.pack < p and p % 4 == 3
            yy = pow(y.pack, (p + 1) // 4, p)
            if F(yy) ** 2 == y:
                yield (F(i), F(yy))
    u, r, s, t = map(F, H['to_short'])
    D = F(H['root']) ** N
    s4 = pow(4, -1, N)
    t4 = (1 - 4 * s4) // N
    Bs = [B0, add(C, B0, U)]
    Ws = [mul(C, 6 * pow(M, -1, N) % N, T) for T in Bs]
    for B, W in zip(Bs, Ws):
        check(v, W, None, B)
    g = points()
    offsets = [next(g), next(g)]
    for Z in offsets:
        Z1 = add(E, Z, P)
        mt = mill(Z) / mill(Z1)
        xt = (Z1[0] - r) / u ** 2
        q0, q1 = (evalpair(Z, None), evalpair(Z1, None))
        for i, W in enumerate(Ws):
            r0, r1 = (evalpair(add(E, Z, v), W), evalpair(add(E, Z1, v), W))
            for a, b in [(0, 0), (1, 7), (12, 23)]:
                c4 = (mt / xt) ** 4 * ratio(r0, a, b) * ratio(q1, a, b) / (ratio(q0, a, b) * ratio(r1, a, b))
                lab = c4 ** s4 * D ** t4
                assert lab ** 4 == c4 and lab ** N == D and (lab == F(H['alpha' + str(i)]))
        print('307: offset x =', Z[0].pack, 'both absolute labels correct on three pairs of linear sections.', flush=True)
    a0, a1 = (F(H['alpha0']), F(H['alpha1']))
    zeta = a1 / a0
    assert zeta ** N == 1 and zeta != 1
    # Check the recorded indices by addition, independently of the table search.
    byidx = {v['i']: v for v in H['branches']}
    R = B0
    a = a0
    for i in range(N):
        row = byidx[i]
        assert F(row['alpha']) == a
        xx, yy = map(F, row['point'])
        assert R == (u * u * xx + r, u ** 3 * yy + s * u * u * xx + t)
        R = add(C, R, U)
        a *= zeta
    assert R == B0 and a == a0
    print('307: all branch indices, absolute roots and both signed coordinates verified.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    if len(sys.argv) != 2:
        raise SystemExit('Pass exactly one argument, the original inert-first-descent.zip.')
    data = Path(sys.argv[1]).read_bytes()
    if hashlib.sha256(data).hexdigest() != EXPECTED:
        raise SystemExit('The supplied archive does not have the expected SHA-256.')
    with ZipFile(io.BytesIO(data)) as archive:
        audit_271()
        audit_surface307()
