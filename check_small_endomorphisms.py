"""Exhaustive synthetic tests for small-endomorphisms.md (python-flint 0.9.0).

These small-field checks expand rational maps and tabulate torsion and logs. They
do not implement the asymptotic high-dimensional or index calculus subroutines.
Points are affine pairs on y^2 = x^3 + A*x + B, with None for infinity.
"""

from itertools import product
from math import gcd, isqrt, prod

from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_mat

from selected_checks import (
    add,
    bar,
    chord,
    compare,
    divpoly,
    elems,
    f,
    kernels,
    miller,
    mul,
    neg,
    oracle,
    points,
    recover_maps,
    scale,
    small_maps,
    small_value,
    tate,
    velu,
)


def fixture(p, sign, D):
    F = fq_default_ctx(p, 4 if p == 29 else 2, "z")
    if p == 839:
        F = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)([11, -1, 1]), var="z")
    x = fq_default_poly_ctx(F).gen()
    # Small Hilbert polynomials (or one explicit j for 839) only seed the tests.
    H = {
        3: x,
        4: x - 1728,
        11: x + 32768,
        12: x - 54000,
        75: x**2 + 654403829760 * x + 5209253090426880,
        15: x**2 + 191025 * x - 121287375,
        23: x**3 + 3491750 * x**2 - 5151296875 * x + 12771880859375,
        95: x - 270 * F.gen() - 459,
    }[D]
    j = min(
        (
            j
            for j, _ in H.roots()
            if D in (3, 4) or p in (29, 59, 83, 251, 1709) or j.frobenius() != j
        ),
        key=lambda z: z.to_list(),
    )
    if j == 0:
        E = F(0), F(1)
    elif j == F(1728):
        E = F(1), F(0)
    else:
        t = j / (1728 - j)
        E = 3 * t, 2 * t
    if j == j.frobenius():
        a, b = (int(v.to_list()[0]) for v in E)
        count1 = 1 + sum(
            1 if u == 0 else 2 if u == 1 else 0
            for u in (pow(i**3 + a * i + b, (p - 1) // 2, p) for i in range(p))
        )
        count = (p + 1) ** 2 - (p + 1 - count1) ** 2
    else:
        count = 1 + sum(1 if y == 0 else 2 for _, y in points(F, E))
    if count != (p + sign) ** 2:
        assert count == (p - sign) ** 2
        a = next(z for z in elems(F) if not z.is_square())
        E = E[0] * a**2, E[1] * a**3
    if p == 839:
        assert E == (689 * F.gen() + 225, 50 * F.gen() + 261)
    return F, x, E, j


def excludes_degree(E, x, m, target):
    """Rule out a cyclic quotient of the target j even over the closure."""

    def torsion(i):
        return divpoly(E, x, i) * (1 if i % 2 else f(E, x))

    # Work over the algebra of all primitive x-coordinates at once.
    g = torsion(m)
    for r in range(2, m + 1):
        if m % r == 0:
            g //= g.gcd(torsion(m // r))
    D = [divpoly(E, x, i, g) for i in range(m + 1)]
    F = 4 * f(E, x)
    s1 = s2 = s3 = 0 * x
    for i in range(1, m):
        top = D[i - 1] * D[i + 1] * (F if i % 2 else 1)
        bot = D[i] ** 2 * (1 if i % 2 else F)
        u = (x - top * bot.inverse_mod(g)) % g
        s1 += u
        s2 += u * u
        s3 += u**3
    A, B = E
    a, b = target
    H = A - 5 * (3 * s2 + (m - 1) * A)
    J = B - 7 * (5 * s3 + 3 * A * s1 + 2 * (m - 1) * B)
    return g.gcd(H**3 * b * b - J**2 * a**3).degree() == 0


def get_pair(p, sign, E, x, M):
    """Minimize the positive discriminant using the product bound."""
    assert 4 * M < p
    seen = []
    best = 4 * M + 1
    pair = None
    for m in range(1, M + 1):
        if seen and 3 * len(seen[0][0]) * m >= best:
            break
        if (p + sign) % m:
            assert excludes_degree(bar(E), x, m, E)
            continue
        for K, v, W in small_maps(bar(E), x, m, E):
            for L, u, U in seen:
                n = len(L)
                # tr(U dual(W)) from the differentials and the degree bound.
                b = isqrt(4 * m * n)
                assert 2 * b < p
                t = next(i for i in range(-b, b + 1) if i == m * v / u + n * u / v)
                D = 4 * m * n - t * t
                if 0 < D < best:
                    best = D
                    pair = (L, u, U), (K, v, W), t
            seen.append((K, v, W))
    if p == 839:
        assert [len(K) for K, _, _ in seen] == [5, 6, 6]
    assert pair is not None
    return pair, best


def maps(p, sign, E, x, M, ell):
    (first, second, h), D = get_pair(p, sign, E, x, M)
    L1, v1, W1 = first
    L2, v2, W2 = second
    m1, m2 = len(L1), len(L2)
    assert m1 * m2 * 3 <= D
    # Center C = W1 dual(W2) - k.
    t = h % 2
    k = (h - t) // 2
    n = (D + t * t) // 4
    assert (p + sign) % n == 0 and 4 * n < p
    u = 1 / (m2 * v2 / v1 - k)
    # Equal degree-n maps with the same differential coincide here, since 4n < p.
    K, w, g = next(z for z in small_maps(E, x, n, E) if z[1] in (u, -u))

    def C(P):
        return scale(u / w, g(P))

    def J1(P):
        return W1(bar(P))

    def J2(P):
        return W2(bar(P))

    lines = list(kernels(E, x, ell))
    assert len(lines) == ell + 1
    for line in lines:
        P = line[1]
        assert C(P) == add(E, W1(scale(sign, bar(W2(bar(P))))), mul(E, -k, P))
    pair_rank, eigen = matrices(E, lines, J1, J2, ell)
    assert pair_rank == (3 if D % ell == 0 else 4)
    for line in lines:
        P = line[1]
        assert add(E, C(J1(P)), neg(J1(C(P)))) == add(
            E, mul(E, h, J1(P)), mul(E, -2 * m1, J2(P))
        )
        assert add(E, C(J2(P)), neg(J2(C(P)))) == add(
            E, mul(E, 2 * m2, J1(P)), mul(E, -h, J2(P))
        )
    # Test whether the shortest connection together with C suffices.
    rank1, _ = matrices(E, lines, C, J1, ell)
    if p == 839:
        assert rank1 == 2 and m1 == 5 and m2 == 6
        assert sum(C(L[1]) in L for L in lines) == 1
        assert all(C(J1(L[1])) == J1(C(L[1])) for L in lines)
    L, v, J = (L1, v1, J1) if rank1 >= 3 else (L2, v2, J2)
    rank, _ = matrices(E, lines, C, J, ell)
    assert rank == (3 if D * len(L) % ell == 0 else 4)
    if rank == 3:
        assert sum(J(R[1]) in R and C(R[1]) in R for R in lines) == 1
    print(
        f"D={D}, pair={(m1, m2)}, rank mod {ell}={pair_rank}, "
        f"eigenlines={eigen}, ranks with C={(rank1, rank)}",
        flush=True,
    )
    return (K, u, C, L, v, J, t), D


def choose(E, p, N, S, P, data):
    """Tiny search for a lift with trace a unit mod R and identity mod S."""
    K, _, C, L, _, J, t = data
    R = N // S

    def centered(k):
        return (k + N // 2) % N - N // 2

    def norm(a, b):
        return a * a + t * a * b + len(K) * b * b

    P = mul(E, S, P)
    U, V = C(P), J(P)
    table = {mul(E, i, P): i for i in range(R)}
    for c, d in [(0, 0), (S, 0), (0, S)]:
        Y = mul(E, S, V if c else C(V)) if c or d else None
        for b in range(0, N, S):
            Z = neg(add(E, Y, mul(E, b, U)))
            if Z not in table:
                continue
            a0 = table[Z]
            a0 = centered(a0 + R * ((1 - a0) * pow(R, -1, S) % S))
            b = centered(b)
            if gcd(2 * a0 + t * b, R) != 1:
                continue
            for i in (0, 1, -1, 2, -2):
                a = a0 + i * N
                z = norm(a, b) + len(L) * p * norm(c, d)
                assert z % R == 0
                if gcd(z // R, N * p) == 1:
                    return a, b, c, d, z // R
    raise AssertionError("no projector")


def matrices(E, K, C, J, ell):
    P = K[0][1]
    Q = next(L[1] for L in K if P not in L)
    log = {
        add(E, mul(E, i, P), mul(E, j, Q)): (i, j)
        for i, j in product(range(ell), repeat=2)
    }
    assert len(log) == ell**2

    def mat(fn):
        return log[fn(P)] + log[fn(Q)]

    def rank(rows):
        rows = [list(row) for row in rows]
        r = 0
        for j in range(4):
            pivot = next((i for i in range(r, len(rows)) if rows[i][j]), None)
            if pivot is not None:
                rows[r], rows[pivot] = rows[pivot], rows[r]
                for i in range(r + 1, len(rows)):
                    rows[i] = [
                        (a * rows[r][j] - b * rows[i][j]) % ell
                        for a, b in zip(rows[i], rows[r])
                    ]
                r += 1
        return r

    return (
        rank([mat(g) for g in (lambda R: R, C, J, lambda R: C(J(R)))]),
        [sum(g(L[1]) in L for L in K) for g in (C, J)],
    )


cases = [
    (11, -1, 5, 3),
    (11, -1, 5, 4),
    (59, 1, 5, 12),
    (1709, 1, 5, 75),
    (103, 1, 13, 15),
    (157, -1, 13, 15),
    (263, 1, 11, 23),
    (389, 1, 13, 23),
    (137, 1, 23, 23),
    (149, 1, 5, 23),
    (839, 1, 5, 95),
    (29, 1, 10, 11),
    (83, 1, 14, 11),
    (251, 1, 21, 15),
    (149, 1, 25, 23),
]


def lift(E, T, Z, terms):
    """Add maps while tracking f(Z), dual(f)(T), h_{f,T}(Z)."""

    def combine(left, right):
        if left is None or right is None:
            return left if right is None else right
        X, U, h = left
        Y, V, k = right
        if X is None or Y is None or X == neg(Y):
            raise ZeroDivisionError
        b = chord(E, neg(T), neg(Y), X)
        return add(E, X, Y), add(E, U, V), h * k * chord(E, neg(U), neg(V), Z) / b

    acc = None
    for a, X, U, h in terms:
        if not a:
            continue
        step = (X if a > 0 else neg(X), U, h)
        term = step
        for bit in bin(abs(a))[3:]:
            term = combine(term, term)
            if bit == "1":
                term = combine(term, step)
        acc = combine(acc, term)
    return acc


def gamma_h(E, data, g, p, sign, order, T, Z):
    K, _, C, L, _, J, t = data
    a, b, c, d, _ = g

    def dual_C(X):
        return add(E, mul(E, t, X), neg(C(X)))

    def hj(B):
        # J = W o Frob, dual(W)(B) = sign * Frob(J(B)).
        R = mul(E, sign, J(B))
        return small_value(bar(E), L, bar(R), order, bar(Z)) * miller(E, p, neg(R), Z)

    terms = [(a, Z, T if a > 0 else neg(T), 1)]
    if b:
        B = dual_C(T if b > 0 else neg(T))
        terms.append((b, C(Z), B, small_value(E, K, B, order, Z)))
    if c:
        terms.append((c, J(Z), neg(J(T)), hj(T)))
    if d:
        B = dual_C(T)
        if J(Z) is None:
            raise ZeroDivisionError
        terms.append((d, C(J(Z)), neg(J(B)), hj(B) * small_value(E, K, B, order, J(Z))))
    return lift(E, T, Z, terms)


def labels(F, E, data, g, p, sign, order, P, Q, T, u, small, Y0):
    """Absolute label from the composite and character from multiplication by N."""

    def get(Z):
        X, U, h = gamma_h(E, data, g, p, sign, order, T, Z)
        assert U == P
        if len(small) > 1:
            if X is None:
                raise ZeroDivisionError
            h *= small_value(E, small, T, order, X, Y0)
        _, V, k = lift(E, Q, Z, [(order, Z, Q, 1)])
        assert V is None
        if h == 0 or k == 0:
            raise ZeroDivisionError
        return X, h, k

    for Z in points(F, E):
        W = add(E, Z, P)
        if W is None or W[0] == P[0]:
            continue
        try:
            X, h, k = get(Z)
            Y, j, r = get(W)
            assert add(E, X, neg(Y)) in small
            return h / j * u * u / (W[0] - P[0]), k / r
        except ZeroDivisionError:
            continue
    raise ValueError("no regular evaluation point")


def check(p, sign, N, D):
    F, x, E, j = fixture(p, sign, D)
    assert (p + sign) % N == 0 and ((p + sign) % (N * N) == 0) == (p == 149 and N == 5)
    print("p, sign, N, j", p, sign, N, j, flush=True)
    primes = [
        q for q in range(2, N + 1) if N % q == 0 and all(q % i for i in range(2, q))
    ]
    # Use the projector directly in every prime case, even when N divides D.
    R = N
    if N not in primes:
        while gcd(R, 6 * D) > 1:
            R //= gcd(R, 6 * D)
    S = N // R
    data, dmin = maps(p, sign, E, x, (D + 3) // 4, max(primes))
    assert D == dmin and gcd(len(data[0]) * len(data[3]), N) == 1
    t = data[-1]
    lines = list(kernels(E, x, N))
    assert len(lines) == N * prod(q + 1 for q in primes) // prod(primes)
    # We realize S^2-torsion over an auxiliary extension at p=29.
    # Only the small S-part is lifted here. No N-division of P is used.
    lifts = {None: None}
    if S > 1:
        assert ((p + sign) % (S * S) == 0) == (p != 29)
        lifts = {mul(E, S, Y): Y for K0 in kernels(E, x, S * S) for Y in K0[1:]}
    checked = 0
    cache = {}
    for Zs in lines:
        P0 = Zs[1]
        Q = next(k[1] for k in lines if all(k[N // q] not in Zs for q in primes))
        g = choose(E, p, N, S, P0, data)
        a, b, _, _, _ = g
        trace = 2 * a + b * t
        if g not in cache:
            K, u, C, L, v, J, t = data
            cache[g] = recover_maps(
                F, E, x, p, N, R, g, (len(K), u, C, len(L), v, J, t)
            )
        V0, chi_dual, phi_r = cache[g]
        assert phi_r(Zs[S]) is None
        small = Zs[::R]
        V, tail = velu(V0, [phi_r(A) for A in small])
        Q1 = tail(phi_r(Q))
        expected, phi = velu(E, Zs)
        assert V == expected and Q1 == phi(Q) and Q1 is not None
        for index in range(1, N):
            if gcd(index, N) > 1:
                continue
            P = Zs[index]
            Ps = mul(E, R * pow(R, -1, S), P)
            Pr = add(E, P, neg(Ps))
            Y0 = add(E, lifts[Ps], mul(E, pow(S * trace, -1, R), Pr))
            T = mul(E, S, Y0)
            # For pi:E -> E/<Ps>, T=[S]Y0=dual(pi)(pi(Y0)).
            # The two orders of quotienting give dual(chi_total)(pi(Y0))
            # = tail(dual(chi)(Y0)).
            B = tail(chi_dual(Y0))
            assert B[1] ** 2 == f(V, B[0])
            if p == 29:
                assert bar(bar(Y0)) != Y0
                assert all(bar(bar(A)) == A for A in (P, Q, T, B, Q1, V))
            w = tate(E, P)[0][0]
            alpha, zeta = labels(F, E, data, g, p, sign, N, P, Q, T, w, small, Y0)
            checked += compare(E, Zs, V, Q1, P, N, B, alpha, zeta, x)
    assert checked == N * len(lines) * sum(gcd(i, N) == 1 for i in range(N))
    print("passed", checked, flush=True)
    return checked


def check_homogeneous_ratio():
    """Check level-four scalar recovery on two elliptic slices of a surface."""
    p, ell, a = 439, 11, 6
    b = ell + a * a
    F = fq_default_ctx(p, 2, "z")
    x = fq_default_poly_ctx(F).gen()
    E = F(1), F(0)

    def rational_points(A):
        for i in range(p):
            y2 = f(A, F(i))
            y = y2 ** ((p + 1) // 4)
            if y * y == y2:
                yield F(i), y
                if y != 0:
                    yield F(i), -y

    samples = list(rational_points(E))
    P = next(Z for Z in samples if mul(E, ell, Z) is None)
    K = [mul(E, i, P) for i in range(ell)]
    Q = next(L[1] for L in kernels(E, x, ell) if L[1] not in K)
    V, phi = velu(E, K)
    _, dual = velu(V, [mul(V, i, phi(Q)) for i in range(ell)])

    def hat(Z):
        return scale(F(1) / ell, dual(Z))

    B = next(Z for Z in rational_points(V) if hat(Z) == P)

    def image(Z, Y):
        return add(E, mul(E, a, Z), neg(hat(Y))), add(V, phi(Z), mul(V, a, Y))

    def fp(x):
        assert x == x.frobenius()
        return int(x.to_list()[0])

    d = 4 * b

    def sections(Z):
        # Basis of H^0(d[O]).
        x, y = map(fp, Z)
        return [pow(x, i, p) for i in range(d // 2 + 1)] + [
            y * pow(x, i, p) % p for i in range(d // 2 - 1)
        ]

    def recover(Y):
        # A common denominator c on this slice must make c, c*x1^2,
        # c*x2^2, c*x1^2*x2^2 sections in the same d-dimensional space.
        rows, values = [], []
        for Z in samples:
            X, U = image(Z, Y)
            if X is not None and U is not None:
                r, s = fp(X[0]) ** 2, fp(U[0]) ** 2
                rows.append(sections(Z))
                values.append((r, s, r * s))
        assert len(rows) > 2 * d
        left, dim = nmod_mat(rows, p).transpose().nullspace()
        assert dim == len(rows) - d
        relations = nmod_mat(left.transpose().tolist()[:dim], p)
        constraints = []
        for col in zip(*values):
            mat = nmod_mat([[z * w % p for z in row] for row, w in zip(rows, col)], p)
            constraints.extend((relations * mat).tolist())
        vector, dim = nmod_mat(constraints, p).nullspace()
        assert dim == 1
        coeff = list(map(int, vector.transpose().tolist()[0]))
        return lambda Z: F(sum(u * v for u, v in zip(coeff, sections(Z))) % p)

    c0 = recover(None)

    def one_branch(T, U):
        v = mul(E, pow(b, -1, ell), T)
        W = mul(V, a * pow(b, -1, ell), U)
        assert image(v, W) == (None, U)
        c1 = recover(W)
        (u, r, s, t), (bt, ct) = tate(E, T)
        rad, direct = oracle(E, ell, T, u, bt, ct)
        expected = (U[0] - r) / u**2, (U[1] - t - s * (U[0] - r)) / u**3
        alpha = next(
            z for z, _ in (x**ell - rad).roots() if direct(z)[0][1::2] == expected
        )

        def h4(Z):
            return miller(E, b, neg(v), Z) ** 4 * c1(add(E, Z, v)) / c0(Z)

        count = 0
        for Z in samples:
            if Z in K:
                continue
            R = add(E, Z, T)
            try:
                value = h4(Z) / h4(R) / ((R[0] - r) / u**2) ** 4
            except ZeroDivisionError:
                continue
            assert value == alpha**4
            count += 1
        return count

    counts = [one_branch(mul(E, i, P), mul(V, i, B)) for i in (1, 2, ell - 1)]
    assert counts == [427] * 3
    print("Surface slice evaluations", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    check_homogeneous_ratio()
    total = sum(check(*c) for c in cases)
    assert total == 46536
    print("total", total)
