"""Synthetic algebra checks for inert-gluing.md. Use python-flint 0.9.0.

The plane tests use finite fields and exact matrices over Z[delta].
The surface tests use dense section traces. The one-seed check uses dense
elliptic interpolation. No general high-dimensional algorithm is timed.
"""

from collections import Counter
from itertools import combinations, product
from math import gcd
from random import Random

from flint import (
    fmpz,
    fmpz_mod_poly_ctx,
    fmpz_poly,
    fq_default_ctx,
    fq_default_poly_ctx,
    nmod,
    nmod_mat,
    nmod_poly,
)

from check_represented import (
    divided_frob,
    extension_points,
    interp,
    rational,
    represented,
)
from selected_checks import (
    add,
    bar,
    divpoly,
    f,
    from_kernel,
    kernels,
    miller,
    mul,
    neg,
    scale,
    velu,
)


def exact(ell):
    u = next(i for i in range(1, ell) if pow(i, (ell - 1) // 2, ell) == ell - 1)
    a = ell + 1
    t = 2 * a + u * ell**4
    p = a * a
    while True:
        p += ell**12
        if fmpz(p).is_prime():
            break
    d = (4 * p - t * t) // ell**4
    assert (
        t * t + d * ell**4 == 4 * p
        and d % ell == -4 * u % ell
        and (p + 1 - t) % (ell**2) == 0
        and (p + 1 - t) % (ell**3) != 0
    )
    return p, t, d


def adj(M, conj):
    return [[conj(x) for x in row] for row in zip(*M)]


def mm(A, B):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def mv(M, u):
    return [sum(x * y for x, y in zip(row, u)) for row in M]


def unit(n, one):
    return [[one * int(i == j) for j in range(n)] for i in range(n)]


def scaled(a, v):
    return [a * x for x in v]


def plus(u, v):
    return [x + y for x, y in zip(u, v)]


def h(u, v):
    return sum(x.frobenius() * y for x, y in zip(u, v))


def rank(ell, vs):
    return nmod_mat([[c for x in v for c in x.to_list()] for v in vs], ell).rank()


class Local:
    def __init__(self, ell, d, p):
        self.ell, self.d, self.p = ell, d, p
        assert pow(-d, (ell - 1) // 2, ell) == ell - 1 and d % p
        self.K = fq_default_ctx(modulus=fmpz_mod_poly_ctx(ell)([d, 0, 1]), var="z")
        self.z = self.K.gen()
        self.poly = fmpz_poly([d, 0, 1])
        # Tiny test tables. In the reduction solve a norm by random trials.
        self.witness = {
            int(a.norm()): a
            for a in (self.K([i, j]) for i, j in product(range(ell), repeat=2))
        }
        self.r = self.witness[ell - 1]

    def residue(self, x):
        return self.K([int(x[0]), int(x[1])])

    def reduce(self, M):
        return [[x % self.poly for x in row] for row in M]

    def check_matrix(self, M, m):
        T = adj(M, lambda x: fmpz_poly([x[0], -x[1]]))
        assert self.reduce(mm(T, M)) == unit(len(M), fmpz_poly([m]))
        assert gcd(m, self.ell * self.p) == 1
        return T

    def reflect(self, w, c):
        # c+bar(c)=h(w,w). Lift w to even coefficients, c to half-norm + z*y.
        assert c != 0 and c + c.frobenius() == h(w, w)
        W = [fmpz_poly([v + (v % 2) * self.ell for v in q.to_list()]) for q in w]

        def bar(x):
            return fmpz_poly([x[0], -x[1]])

        t = sum(a * bar(a) for a in W) % self.poly
        assert t[1] == 0 and t[0] % 2 == 0
        for j in range(3):
            C = fmpz_poly([t[0] // 2, c.to_list()[1] + j * self.ell])
            b = int((C * bar(C) % self.poly)[0])
            if b % self.p:
                break
        assert self.residue(C) == c and b % self.p
        R = self.reduce(
            [
                [bar(C) * (int(i == j) * C - x * bar(y)) for j, y in enumerate(W)]
                for i, x in enumerate(W)
            ]
        )
        self.check_matrix(R, b * b)
        V = [
            [self.K(int(i == j)) - x * y.frobenius() / c for j, y in enumerate(w)]
            for i, x in enumerate(w)
        ]
        assert [[self.residue(x) for x in r] for r in R] == [
            scaled(self.K(b), r) for r in V
        ]
        return V, R, b * b

    def lift(self, r, stable):
        # For a stable graph we need v_ell(1+Norm(R))=1.
        # For a line we need Norm(R) prime to p*ell.
        a, b = map(int, r.to_list())
        assert a or b
        for j in range(4):
            x, y = (a + j * self.ell, b) if a else (a, b + j * self.ell)
            m = x * x + self.d * y * y + int(stable)
            if stable:
                assert m % self.ell == 0
                m //= self.ell
            if gcd(m, self.p * self.ell) == 1:
                return fmpz_poly([x, y]), m
        raise AssertionError

    def blocks(self):
        # The stable plane and every seeded line, in the torsion basis.
        z, K = self.z, self.K
        R, m = self.lift(self.r, True)
        one = fmpz_poly([1])
        D = [[one, fmpz_poly([R[0], -R[1]])], [-R, one]]
        assert self.reduce(mm(adj(D, lambda x: fmpz_poly([x[0], -x[1]])), D)) == unit(
            2, one * (m * self.ell)
        )
        C = [[self.residue(x) for x in row] for row in D]
        assert C[0][0] == 1 and mv(C, [K(1), self.r]) == [K(0), K(0)]
        lines = [K([1, i]) for i in range(self.ell)] + [z]
        for seed, target in product(lines, repeat=2):
            c, m = self.lift(target / seed, False)
            a = self.residue(c)
            assert a.frobenius() * target == K(m) * seed

    def normalize(self, H):
        # H is a list of column vectors. Move nonisotropic columns to axes.
        ell, g = self.ell, len(H)
        one = self.K(1)
        es = unit(g, one)
        assert rank(ell, H) == g
        assert all(h(x, y).to_list()[1] == 0 for x in H for y in H)
        defect = rank(ell, H + [scaled(self.z, v) for v in H]) - g
        gram = [[int(h(x, y).to_list()[0]) for y in H] for x in H]
        assert nmod_mat(gram, ell).rank() == defect
        rest = H[:]
        transform = unit(g, fmpz_poly([1]))
        multiplier = 1
        count = 0

        def move(u, v, other=None):
            nonlocal rest, transform, multiplier, count
            norm = h(u, u)
            assert norm != 0 and h(v, v) == norm
            if u == v:
                return other
            steps = [v]
            if h(v, u) == norm:
                steps = [scaled(-one, v), v]
            for t in steps:
                w = plus(u, scaled(-one, t))
                A, B, m = self.reflect(w, h(w, u))
                transform = self.reduce(mm(B, transform))
                multiplier *= m
                count += 1
                rest = [mv(A, x) for x in rest]
                if other is not None:
                    other = mv(A, other)
                u = mv(A, u)
                assert u == t
            return other

        basis = []
        for i in range(defect):
            u = next((v for v in rest if h(v, v) != 0), None)
            if u is None:
                j, k = next(
                    (j, k)
                    for j, x in enumerate(rest)
                    for k, y in enumerate(rest)
                    if h(x, y) != 0
                )
                rest[j] = u = plus(rest[j], rest[k])
            rest.remove(u)
            v = scaled(self.witness[int(h(u, u).to_list()[0])], es[i])
            move(u, v)
            basis.append(v)
            rest = [plus(x, scaled(-h(v, x) / h(v, v), v)) for x in rest]
        assert len(rest) % 2 == 0 and all(h(v, w) == 0 for v in rest for w in rest)
        for i in range(defect, g, 2):
            u = rest[0]
            j = next(j for j, x in enumerate(u) if x != 0)
            v = scaled(one / u[j].frobenius(), es[j])
            v = plus(v, scaled(-h(v, v) / 2, u))
            assert h(v, v) == 0 and h(u, v) == 1
            a = plus(scaled(one / 2, u), v)
            b = plus(scaled(one / 2, u), scaled(-one, v))
            b = move(a, es[i], b)
            move(b, scaled(self.r, es[i + 1]))
            w = plus(es[i], scaled(self.r, es[i + 1]))
            basis.extend([w, scaled(self.z, w)])
            projected = [plus(x, scaled(-x[i], w)) for x in rest]
            rest = []
            for x in projected:
                if rank(ell, rest + [x]) > len(rest):
                    rest.append(x)
        assert not rest and count <= 2 * g
        T = self.check_matrix(transform, multiplier)
        C = [[self.residue(x) for x in r] for r in transform]
        D = [[self.residue(x) for x in r] for r in T]
        assert rank(ell, basis) == g
        assert rank(ell, basis + [mv(C, v) for v in H]) == g
        assert rank(ell, H + [mv(D, v) for v in basis]) == g
        return defect

    def planes(self):
        ell, z, K = self.ell, self.z, self.K
        stats = Counter()
        for a, b, c, e in product(range(ell), repeat=4):
            if (a * e - b * c) % ell != ell - 1:
                continue
            H = [[K(1), K([a, c])], [z, K([b, e])]]
            commutes = a == e and (b + self.d * c) % ell == 0
            defect = self.normalize(H)
            assert defect == (0 if commutes else 2)
            stats["stable" if commutes else "mixed"] += 1
        lines = [K([1, t]) for t in range(ell)] + [z]
        for a, b in product(lines, repeat=2):
            defect = self.normalize([[a, K(0)], [K(0), b]])
            assert defect == 2
            stats["product"] += 1
        assert stats["stable"] == ell + 1 and sum(stats.values()) == (ell + 1) * (
            ell * ell + 1
        )
        print(
            f"ell={ell} planes: {stats['stable']} stable, {stats['mixed']} other graphs, {stats['product']} products"
        )

    def larger(self):
        rng = Random(2026)

        def scalar():
            return self.K([rng.randrange(self.ell), rng.randrange(self.ell)])

        total = 0
        for g in range(3, 7):
            es = unit(g, self.K(1))
            for j in range(g // 2 + 1):
                d = g - 2 * j
                H = es[:d]
                for k in range(d, g, 2):
                    v = plus(es[k], scaled(self.r, es[k + 1]))
                    H.extend([v, scaled(self.z, v)])
                for _ in range(3):
                    w = [scalar() for _ in range(g)]
                    c = h(w, w) / 2 + self.z * self.K(rng.randrange(self.ell))
                    if c != 0:
                        H = [plus(x, scaled(-h(w, x) / c, w)) for x in H]
                for _ in range(g):
                    a, b = rng.sample(range(g), 2)
                    H[a] = plus(H[a], H[b])
                assert self.normalize(H) == d
                total += 1
        assert total == 12
        print(f"ell={self.ell} higher dimensions: {total} cases")


JET = 15


def points(E, p):
    for i in range(p):
        x = nmod(i, p)
        s = f(E, x)
        if pow(int(s), (p - 1) // 2, p) == 1:
            yield x, s.sqrt()


def frame(E, T, ell, t, u):
    # t^ell f_{ell,-T}(Z), evaluated at t=-x(Z)/y(Z)
    P = neg(T)
    Q = P
    v = t**0
    for i in range(1, ell):
        if Q == T:
            c = u - Q[0] * t**2
            assert i == ell - 1
        else:
            x, y = P
            slope = (3 * x * x + E[0]) / (2 * y) if P == Q else (Q[1] - y) / (Q[0] - x)
            c = (u * (1 + slope * t) + (y - slope * x) * t**3) * (
                u + (x + Q[0] - slope * slope) * t**2
            ).inverse_series_trunc(JET)
        v = (v * c).truncate(JET)
        Q = add(E, Q, P)
    assert Q is None and v[0] == 1
    return v


def rows(E, p, ell, T, base, t, u):
    # At infinity the trivialization includes t^(4 ell).
    D = 4 * ell
    if T is None:
        return [
            t.pow_trunc(D - 2 * j, JET) * u.pow_trunc(j, JET) for j in range(D // 2 + 1)
        ] + [
            -t.pow_trunc(D - 3 - 2 * j, JET) * u.pow_trunc(j + 1, JET)
            for j in range(D // 2 - 1)
        ], nmod(1, p)

    def g(Z):
        return miller(E, ell, neg(T), Z)

    c = g(base) * g(neg(add(E, base, T)))
    assert c != 0
    v = frame(E, T, ell, t, u).pow_trunc(4, JET) / c**2
    x, y = T
    slope = ((-u - y * t**3) * (u - x * t**2).inverse_series_trunc(JET + 3)).truncate(
        JET + 3
    )
    X = (slope * slope - u).right_shift(2).truncate(JET + 1) - x
    Y = (slope * (x - X)).right_shift(1).truncate(JET) - y
    assert X[0] == x and Y[0] == y and (Y**2 - f(E, X)).truncate(JET) == 0
    powers = [v]
    for _ in range(D // 2):
        powers.append((powers[-1] * X).truncate(JET))
    return powers + [(a * Y).truncate(JET) for a in powers[: D // 2 - 1]], c**2


def finite(E, p, ell, T, Z, c):
    X, Y = add(E, T, Z)
    v = nmod(1, p) if T is None else miller(E, ell, neg(T), Z) ** 4 / c
    powers = [v]
    for _ in range(2 * ell):
        powers.append(powers[-1] * X)
    return powers + [a * Y for a in powers[: 2 * ell - 1]]


def pivots(M):
    mat, rk = M.rref()
    return [next(i for i, x in enumerate(row) if x != 0) for row in mat.tolist()[:rk]]


class Sections:
    def __init__(self, E, p, ell, T):
        self.E, self.p, self.ell, self.T = E, p, ell, T
        self.D = 4 * ell
        t = nmod_poly([0, 1], p)
        u = t**0
        for _ in range(6):
            v = u.inverse_series_trunc(JET + 3)
            u = (1 - E[0] * t**4 * v - E[1] * t**6 * v * v).truncate(JET + 3)
        self.samples = []
        for Z in points(E, p):
            if Z not in T:
                self.samples.append(Z)
            if len(self.samples) == 46:
                break
        self.jet, self.c = zip(*(rows(E, p, ell, Y, self.samples[0], t, u) for Y in T))
        self.cache = {}

    def data(self, Z):
        if Z not in self.cache:
            self.cache[Z] = [
                finite(self.E, self.p, self.ell, Y, Z, c)
                for Y, c in zip(self.T, self.c)
            ]
        return self.cache[Z]

    def gluing(self, H):
        """Trace all product monomials, then keep 16 independent columns."""
        perm = [self.T.index(x) for x in H]

        def values(X, Y):
            left = nmod_mat(self.data(X), self.p).transpose()
            right = nmod_mat([self.data(Y)[j] for j in perm], self.p)
            return (left * right).entries()

        Z = self.samples
        A = nmod_mat([values(X, Y) for X, Y in zip(Z[:23], Z[23:])], self.p)
        basis = pivots(A)
        assert len(basis) == 16

        def at(X, Y):
            t = values(X, Y)
            return [t[i] for i in basis]

        def origin(sign):
            B = perm if sign == 1 else [self.T.index(neg(x)) for x in H]
            # For Y=-X use the inverse-point action on monomials.
            coord = []
            for k in basis:
                a, b = divmod(k, self.D)
                r = sum(left[a] * self.jet[j][b] for left, j in zip(self.jet, B))
                if sign == -1 and b > self.D // 2:
                    r = -r
                coord.append(r.truncate(JET))
            return coord

        return at, origin


def recover(p, jet):
    """Find the normalized short map from a projective length-15 jet."""
    rows = [
        [r[i] for i in range(JET)] + [int(i == j) for j in range(16)]
        for i, r in enumerate(jet)
    ]
    mat, _ = nmod_mat(rows, p).rref()
    M = mat.tolist()
    piv = [next((j for j, y in enumerate(row[:JET]) if y != 0), None) for row in M]
    assert piv[:8] == [0, 1, 2, 3, 4, 5, 6, 8] and all(x is None for x in piv[8:]), piv

    def get(i):
        return nmod_poly(M[i][:JET], p)

    t = nmod_poly([0, 1], p)
    inv = get(7).right_shift(8).inverse_series_trunc(7)
    X = (get(6).right_shift(6) * inv).truncate(7)
    assert X[1] == 0
    r = X[2]
    X -= r * t**2
    Y = (-get(5).right_shift(5) * inv).truncate(7)
    s = Y[1]
    Y -= s * t * X
    h = Y[3]
    Y -= h * t**3
    U = (Y**2 - X**3).truncate(7)
    a, b = U[4], U[6]
    assert U == (a * t**4 * X + b * t**6).truncate(7)

    def ev(w):
        def sec(j):
            return sum(x * y for x, y in zip(M[j][JET:], w))

        c = sec(7)
        if c == 0:
            return None
        x = sec(6) / c - r
        y = -sec(5) / c - s * x - h
        assert y * y == f((a, b), x)
        return x, y

    return (a, b), ev


def order(p, t, n):
    a, b = 2, t
    for _ in range(n):
        a, b = b, t * b - p * a
    return p**n + 1 - a


curves = [
    (5, 541, 17, 3, 0, 3),
    (5, *exact(5), 892033110, 675148212),
    (7, *exact(7), 143583113667, 110415830378),
]


def trace(E, p, t):
    n = p + 1 - t
    assert t * t <= 4 * p and t % p and 4 * E[0] ** 3 + 27 * E[1] ** 2 != 0
    fac = fmpz(n).factor()
    for i, X in enumerate(points(E, p)):
        m = n
        assert mul(E, m, X) is None and i < 80
        for r, _ in fac:
            while m % r == 0 and mul(E, int(m // r), X) is None:
                m //= int(r)
        if m * m > 16 * p:
            return m
    raise RuntimeError


def top(ell, p, t, d, a, b):
    """Independent test only. Lift two basis vectors to ell^3-torsion."""
    assert (p + 1 - t) % (ell * ell) == 0 and (p + 1 - t) % (ell**3) != 0
    h = d // 4 if d % 4 == 0 else d
    assert (-d) % 4 == 1 or (d % 4 == 0 and (-h) % 4 in (2, 3))
    assert all(e == 1 for _, e in fmpz(h).factor())
    n = ell * ell
    assert (
        fmpz(p).is_prime()
        and d * n * n == 4 * p - t * t
        and pow(-d, (ell - 1) // 2, ell) == ell - 1
    )
    m = trace((nmod(a, p), nmod(b, p)), p, t)
    print(f"p={p} point order {m}")
    F = fq_default_ctx(p, n, "w")
    E = F(a), F(b)
    r = order(p, t, n)
    assert r % (ell**6) == 0 and (r // ell**6) % ell
    data = []
    for i in range(1, 300):
        x = F([i, 1])
        s = f(E, x)
        if not s.is_square():
            continue
        T = mul(E, r // ell**6, (x, s.sqrt()))
        P = mul(E, n, T)
        if P is None:
            continue
        Q = add(E, mul(E, 2, bar(T)), mul(E, -t, T))
        assert (
            P == bar(P)
            and Q == bar(Q)
            and mul(E, ell, P) is None
            and mul(E, ell, Q) is None
        )
        assert mul(E, n, bar(T)) == P
        assert mul(E, ell, bar(T)) == mul(E, ell * (t * pow(2, -1, n) % n), T)
        assert bar(T) != T and tuple(c.frobenius(ell) for c in T) != T
        if not data:
            data = [P, Q]
            pts = {(mul(E, j, P), mul(E, j, Q)) for j in range(ell)}
            assert all(X != Q for X, _ in pts)
            choices = {
                add(E, A, mul(E, h, Q)): add(E, B, mul(E, -h * d, P))
                for A, B in pts
                for h in range(ell)
            }
            assert len(choices) == ell * ell
        else:
            assert choices[P] == Q
            if all(X != P for X, _ in pts):
                return tuple(
                    tuple(nmod(int(c.to_list()[0]), p) for c in R) for R in data
                )
    raise RuntimeError


def demo(ell, p, t, d, a, b):
    E = nmod(a, p), nmod(b, p)
    P, Q = top(ell, p, t, d, a, b)
    T = [add(E, mul(E, i, P), mul(E, j, Q)) for i, j in product(range(ell), repeat=2)]
    assert len(set(T)) == ell * ell
    assert all(f(E, u) == v * v for u, v in T[1:])
    lines = [
        [mul(E, j, X) for j in range(ell)]
        for X in [add(E, P, mul(E, i, Q)) for i in range(ell)] + [Q]
    ]
    sec = Sections(E, p, ell, T)
    test = []
    for Z in points(E, p):
        if Z not in T and Z not in sec.samples:
            test.append(Z)
        if len(test) == 4 * ell + 1:
            break
    assert len(test) == 4 * ell + 1
    count = 0
    x = nmod_poly([0, 1], p)
    for K, L in combinations(lines, 2):
        mapping = {add(E, u, v): add(E, u, neg(v)) for u in K for v in L}
        H = [mapping[X] for X in T]
        at, origin = sec.gluing(H)
        XY = test[:2]
        w = at(*XY)
        i = next(i for i, a in enumerate(w) if a != 0)
        for A in (P, Q):
            v = at(add(E, XY[0], A), add(E, XY[1], mapping[A]))
            assert v[i] != 0 and all(a * v[i] == b * w[i] for a, b in zip(w, v))
        for sign, R in [(1, K), (-1, L)]:
            # A projective jet can vary by any common unit.
            unit_series = nmod_poly([3, 5, 1], p)
            B, ev = recover(p, [(v * unit_series).truncate(JET) for v in origin(sign)])
            A, ref = velu(E, R)
            assert A == B, (A, B)
            roots = divpoly(B, x, ell).roots()
            assert len(roots) == (ell * ell - 1) // 2
            assert all(pow(int(f(B, r)), (p - 1) // 2, p) == 1 for r, _ in roots)

            def eval_at(Z, ev=ev, at=at, sign=sign):
                return ev(at(Z, Z if sign == 1 else neg(Z)))

            for Z in test:
                assert eval_at(Z) == ref(Z)
            # Translate to avoid all affine Miller exceptions, even on E[ell].
            Y = test[0]
            V = eval_at(Y)
            for D in T:
                assert add(B, eval_at(add(E, Y, D)), neg(V)) == ref(D)
            count += 1
    assert count == ell * (ell + 1)
    print(
        f"p={p} ell={ell} field degree {ell * ell}: {count // 2} gluings, {count} restrictions, {count * (len(T) + len(test))} signed comparisons"
    )


def transfer():
    """One explicit seed at p=541. Split phi0 * conjugate(c) by kernel gcd."""
    p, ell, t, z = 541, 5, 17, 25
    F = fq_default_ctx(p, 2, "w")
    x = fq_default_poly_ctx(F).gen()
    E = F(0), F(3)
    delta, d, s = divided_frob(F, E, x, p, z, t)
    K0 = next(kernels(E, x, ell))
    _, A, phi0, dual0 = represented(F, x, E, K0)
    seen = set()
    test = [None, *rational(F, E)]
    assert len(test) == p + 1 - t
    for a, b in [(1, i) for i in range(-2, 3)] + [(0, 1)]:
        m = a * a + d * b * b

        def act(Z, sign, a=a, b=b):
            return add(E, mul(E, a, Z), mul(E, sign * b, delta(Z)))

        def forward(Z):
            return phi0(act(Z, -1))

        def reverse(Z):
            return act(dual0(Z), 1)

        _, den = interp(
            x,
            ell * m,
            ell * (a + b * s),
            ((Z, reverse(Z)) for Z in extension_points(F, A)),
        )
        g = divpoly(A, x, m) ** 2
        if m % 2 == 0:
            g *= 4 * f(A, x)
        ker = den.gcd(g).monic()
        assert ker.degree() == m - 1
        W, h = from_kernel(A, x, ker)
        u = (a - b * s) / m
        B = W[0] * u**4, W[1] * u**6

        def rhs(Z, u=u, h=h, forward=forward):
            return scale(u, h(forward(Z)))

        phi, _ = interp(
            x, ell, F(1), ((mul(E, m, Z), rhs(Z)) for Z in extension_points(F, E))
        )
        K = [act(X, 1) for X in K0]
        seen.add(frozenset(K))
        V, ref = velu(E, K)
        assert B == V
        for Z in test:
            assert rhs(Z) == phi(mul(E, m, Z)) and phi(Z) == ref(Z)
    assert len(seen) == ell + 1
    print(
        f"p={p} one seed: {len(seen)} lines, {len(test) * len(seen)} signed comparisons"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for ell in (5, 7, 11):
        p, t, d = exact(ell)
        model = Local(ell, d, p)
        model.blocks()
        model.planes()
        model.larger()
    for row in curves:
        demo(*row)
    transfer()
