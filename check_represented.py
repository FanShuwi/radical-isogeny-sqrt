"""Small synthetic checks for represented-quotients.md (python-flint 0.9.0).

The ordinary path reconstructs maps by interpolation and kernel gcd in tiny
fields. The supplied-map path has an explicit point evaluator. Neither path
implements general HD conversion or index calculus. Both recover full product
sections from projective point evaluations and check against direct formulas.
"""

from itertools import pairwise
from math import gcd
from random import Random

from flint import fq_default_ctx, fq_default_poly_ctx, nmod_mat

from selected_checks import (
    add,
    bar,
    divpoly,
    f,
    from_kernel,
    kernels,
    long_velu,
    miller,
    mul,
    neg,
    oracle,
    scale,
    small_value,
    tate,
    velu,
    verify_change,
)


def rational(F, E):
    for i in range(int(F.characteristic())):
        x = F(i)
        yy = f(E, x)
        if yy.is_square():
            y = yy.sqrt()
            if y.frobenius() != y:
                continue
            yield x, y
            if y != 0:
                yield x, -y


def fp(t):
    assert t.frobenius() == t
    return int(t.to_list()[0])


def interp(x, n, differential, pairs):
    """Tiny rational-map oracle. Input pairs (Z, f(Z)), exact degree n."""
    z = x**0
    top, bot = 0 * x, z
    m = z
    used = set()
    for A, B in pairs:
        if not A or not B or A[0] in used:
            continue
        u = A[0]
        used.add(u)
        top += m * ((B[0] - top(u)) / m(u))
        m *= x - u
        if len(used) == 2 * n:
            break
    assert len(used) == 2 * n
    other = 0 * x
    while top.degree() > n:
        q, r = divmod(m, top)
        m, top, other, bot = top, r, bot, other - q * bot
    assert top.degree() == n and bot.degree() == n - 1 and top.gcd(bot).degree() == 0
    top, bot = top / bot.leading_coefficient(), bot.monic()
    assert all(c.frobenius() == c for h in (top, bot) for c in h)
    assert top.leading_coefficient() * differential**2 == 1
    num = (top.derivative() * bot - top * bot.derivative()) / differential

    def ev(A):
        if A is None or bot(A[0]) == 0:
            return None
        x0, y = A
        v = bot(x0)
        return top(x0) / v, y * num(x0) / (v * v)

    return ev, bot


def extension_points(F, E):
    p = int(F.characteristic())
    for j in range(1, p):
        for i in range(p):
            u = F([i, j])
            v = f(E, u)
            if v.is_square():
                yield u, v.sqrt()


def divided_frob(F, E, x, p, z, t):
    """Realize (2*pi - t)/z, cancelling a 2 for smaller test degrees."""
    g = gcd(2, t)
    a = t // g
    n = (4 * p - t * t) // (g * g * z * z)
    assert a * a + n * z * z == (2 // g) ** 2 * p

    def raw(Z):
        return add(E, mul(E, 2 // g, bar(Z)), mul(E, -a, Z))

    def samples():
        return ((mul(E, z, Z), raw(Z)) for Z in extension_points(F, E))

    s = -F(a) / z
    delta, _ = interp(x, n, s, samples())
    # Compare x-maps of degree n*z^2 on >4*n*z^2 distinct inputs Z.
    # Their signed ordinates agree by differentiation and the known multiplier.
    for i, (Q, R) in enumerate(samples(), 1):
        assert delta(Q) == R
        if i > 4 * n * z * z:
            break
    assert i > 4 * n * z * z
    return delta, n, s


def split(F, E, x, degree, delta, n, s, m, Xs):
    """Solve gamma=delta-[m]=chi phi. Use explicit tiny maps for the split."""
    h = (m * m + n) // degree
    assert h * degree == m * m + n and gcd(h, degree * int(F.characteristic())) == 1

    def gamma(X):
        return add(E, delta(X), mul(E, -m, X))

    def dual(X):
        return add(E, neg(delta(X)), mul(E, -m, X))

    _, den = interp(
        x, n + m * m, -s - m, ((Z, dual(Z)) for Z in extension_points(F, E))
    )
    kernel = divpoly(E, x, h) ** 2
    if h % 2 == 0:
        kernel *= 4 * f(E, x)
    k = kernel.gcd(den).monic()
    assert k.degree() == h - 1
    W, mu = from_kernel(E, x, k)
    c = (s - m) / h
    V = W[0] * c**4, W[1] * c**6

    def companion(Z):
        return scale(c, mu(Z))

    phi, _ = interp(x, degree, F(1), ((mul(E, h, Z), companion(gamma(Z))) for Z in Xs))
    hat, _ = interp(x, degree, F(degree), ((companion(Z), dual(Z)) for Z in Xs))
    for X in Xs:
        assert companion(gamma(X)) == phi(mul(E, h, X))
        assert hat(companion(X)) == dual(X)
        assert hat(phi(X)) == mul(E, degree, X)
    return V, phi, hat


def represented(F, x, E, K):
    """The second input model. Prepare a signed test map and dual."""
    N = len(K)
    V, phi = velu(E, K)
    pairs = ((phi(Z), mul(E, N, Z)) for Z in extension_points(F, E))
    hat, _ = interp(x, N, F(N), pairs)
    assert all(hat(phi(Z)) == mul(E, N, Z) for Z in rational(F, E))
    return K, V, phi, hat


def local_divisor(F, E, x, p, ell, xs):
    """Largest ell-power dividing 2*pi-t, from the curve alone.

    In these tests ell divides both #E and p-1, so scalar Frobenius mod
    ell means full rational ell-torsion. All further division tests can
    therefore use rational torsion too.
    """
    t = p - len(xs)
    assert (2 - t) % ell == 0
    top = [T for T in xs if mul(E, ell, T) is None]
    if len(top) + 1 == ell:
        return 1, None
    assert len(top) + 1 == ell**2
    z = ell
    while True:
        result = divided_frob(F, E, x, p, z, t)
        if any(result[0](T) is not None for T in top):
            return z, result
        z *= ell


def check_order(F, V, x, p, ell, z, same):
    # Recompute the local index on the output independently of its map.
    target, _ = local_divisor(F, V, x, p, ell, list(rational(F, V)))
    assert (z == target) == same
    return target


def ordinary_fixture(p, a, b, ell, exp, expected):
    """Divide the Frobenius expression as far as possible at ell."""
    N = ell**exp
    F = fq_default_ctx(p, 2, "z")
    x = fq_default_poly_ctx(F).gen()
    E = F(a), F(b)
    Xs = list(rational(F, E))
    t = p - len(Xs)
    assert t % p and (p + 1 - t) % (N * N) == 0 and (p + 1 - t) % (ell * N * N)
    lines = list(kernels(E, x, N))
    assert len(lines) == N + N // ell
    for K in lines:
        assert all(bar(Z) == Z for Z in K)
    marks = {K[1] for K in lines}
    assert not any(mul(E, N, Z) in marks for Z in Xs)
    z, result = local_divisor(F, E, x, p, ell, Xs)
    delta, n, s = result
    print("ordinary", p, "N", N, "t", t, "divisor", z, "norm", n, flush=True)
    matches = []
    blocked = []
    for K in lines:
        P = K[1]
        Y = delta(P)
        m = digit_log(E, Xs, p, ell, N, P, Y)
        assert m == (K.index(Y) if Y in K else None)
        if m is None:
            # For the inert fixture the exponent of Frobenius divisibility
            # is larger than the marked exponent. All roots exist anyway.
            if p == 541:
                blocked.append(represented(F, x, E, K))
            else:
                (u, *_), (bt, ct) = tate(E, P)
                rad, _ = oracle(E, N, P, u, bt, ct)
                assert not any(r.frobenius() == r for r, _ in (x**N - rad).roots())
            continue
        m = m - N if 2 * m > N else m
        assert (n + m * m) % N == 0
        if (n + m * m) % (N * ell) == 0 and m % ell == 0:
            assert p == 577 and m == 0
            blocked.append(represented(F, x, E, K))
            continue
        m = next(
            v
            for v in (m, m + N, m + 2 * N, m + 3 * N)
            if gcd((n + v * v) // N, p * ell) == 1
        )
        V, phi, hat = split(F, E, x, N, delta, n, s, m, Xs)
        D, ref = velu(E, K)
        assert D == V and all(phi(Z) == ref(Z) for Z in Xs)
        matches.append((K, V, phi, hat))
    for _, V, _, _ in matches:
        check_order(F, V, x, p, ell, z, True)
    for _, V, _, _ in blocked:
        target = check_order(F, V, x, p, ell, z, False)
        assert (p, z, target) in ((577, 9, 27), (541, 25, 5))
    assert (len(matches), len(blocked)) == expected
    return (F, x, E, N, matches), (F, x, E, N, blocked)


cases = [
    (311, 18, 12, 5, 1, (2, 0)),
    (331, 136, 201, 5, 1, (1, 0)),
    (577, 135, 450, 3, 2, (2, 1)),
    (541, 0, 3, 5, 1, (0, 6)),
]


def basis(P, d, p):
    # L(d[O]), d divisible by four. At O take the coefficient of t^(-d).
    h = d // 2
    if P is None:
        return [int(i == h) for i in range(d)]
    x, y = map(fp, P)
    xs = [1]
    for _ in range(h):
        xs.append(x * xs[-1] % p)
    return xs + [y * v % p for v in xs[: h - 1]]


def product_section(F, E, V, step, r):
    """Find the section for (4[O],4[O]) at the output, up to ONE scalar."""
    p = int(F.characteristic())
    d = 4 * r
    xs, ys = list(rational(F, E)), list(rational(F, V))

    def row(samples, fn):
        rows, values = [], []
        for P in samples:
            X, Y = fn(P)
            if X is None or Y is None:
                continue
            u, v = fp(X[0]) ** 2 % p, fp(Y[0]) ** 2 % p
            values.append((u, v, u * v % p))
            rows.append(basis(P, d, p))
            if len(rows) > 2 * d:
                break
        assert len(rows) == 2 * d + 1
        mat = nmod_mat(rows, p)
        left, nullity = mat.transpose().nullspace()
        assert nullity == len(rows) - d
        relations = nmod_mat(left.transpose().tolist()[:nullity], p)
        eq = []
        for col in zip(*values):
            C = nmod_mat([[a * b % p for a in row] for row, b in zip(rows, col)], p)
            eq.extend((relations * C).tolist())
        ker, dim = nmod_mat(eq, p).nullspace()
        assert dim == 1
        return nmod_mat([ker.transpose().tolist()[0]], p)

    def vec(Z):
        return nmod_mat([basis(Z, d, p)], p)

    # Calibrate one column, then every row against that same column.
    X0 = xs[0]
    col = row(ys, lambda Y: step(X0, Y))
    vx = vec(X0).transpose()
    U, H = [], []
    for Y in ys:
        value = int((col * vec(Y).transpose())[0, 0])
        if not value:
            continue
        c = row(xs, lambda X, Y=Y: step(X, Y))
        link = int((c * vx)[0, 0])
        assert link
        U.append(basis(Y, d, p))
        H.append((c * (value * pow(link, -1, p) % p)).tolist()[0])
        if len(U) >= d and nmod_mat(U, p).rank() == d:
            break
        if len(U) == d:
            # A nonzero degree-d section can vanish at d distinct points.
            # Replacing the last point by a new one then gives full rank.
            U.pop()
            H.pop()
    assert len(U) == d
    co = nmod_mat(U, p).inv() * nmod_mat(H, p)
    assert (co * vx).transpose() == col

    rows = [[int(c) for c in row] for row in co.tolist()]

    # Some fourth division points lie outside the prime field.
    def extended(P):
        if P is None:
            return [F(b) for b in basis(None, d, p)]
        x, y = P
        xs = [F(1)]
        for _ in range(d // 2):
            xs.append(xs[-1] * x)
        return xs + [y * z for z in xs[: d // 2 - 1]]

    def evaluate(X, Y):
        if all(
            Q is None or Q[0].frobenius() == Q[0] and Q[1].frobenius() == Q[1]
            for Q in (X, Y)
        ):
            return F(int((vec(Y) * co * vec(X).transpose())[0, 0]))
        u, v = extended(X), extended(Y)
        return sum(sum(a * b for a, b in zip(row, u)) * w for row, w in zip(rows, v))

    # Extra chart checks, including O. On each factor 1 and x^2 have no common zero.
    test = [None] + xs[: d + 1] + xs[-d - 1 :]
    test_y = [None] + ys[: d + 1] + ys[-d - 1 :]
    for i, X in enumerate(test):
        for Y in (None, test_y[i], test_y[-i - 1]):
            R, S = step(X, Y)
            assert (evaluate(X, Y) == 0) == (R is None or S is None)
    assert d * d == co.nrows() * co.ncols()
    return evaluate


def lift(F, E, V, N, phi, hat, steps):
    """Compose the sections without expanding the lift of the composite."""

    def matrix(a, c):
        def step(X, Y):
            return (
                add(E, mul(E, a, X), mul(E, -c, hat(Y))),
                add(V, mul(V, c, phi(X)), mul(V, a, Y)),
            )

        return step

    A, C = 1, 0
    parts = []
    for a, c in steps:
        step = matrix(a, c)
        r = a * a + N * c * c
        parts.append((step, r, product_section(F, E, V, step, r)))
        A, C = a * A - N * c * C, c * A + a * C
    b = A * A + N * C * C
    assert C == 1

    def q(Z, Y):
        # At Y=O evaluate the leading coefficient in the second variable.
        # The slice-dependent source normalization cancels in a ratio.

        val = F(1)
        for step, r, h in parts:
            val = val**r * h(Z, Y)
            if val == 0:
                raise ZeroDivisionError
            Z, Y = step(Z, Y)
        return val

    def power(P, B, modulus=N):
        inv = pow(b, -1, modulus)
        v = mul(E, inv, P)
        w = mul(V, A * inv, B)
        assert matrix(A, 1)(v, w) == (None, B)

        def h4(Z):
            if Z is None or add(E, Z, v) is None:
                raise ZeroDivisionError
            return miller(E, b, neg(v), Z) ** 4 * q(add(E, Z, v), w) / q(Z, None)

        return h4

    return power


def quarters(E, P, x, N):
    if N % 2:
        return [mul(E, pow(4, -1, N), P)]
    G = (x - P[0]) * 4 * f(E, x) * divpoly(E, x, 4) ** 2 - divpoly(E, x, 3) * divpoly(
        E, x, 5
    )
    roots = sorted([v for v, _ in G.roots()], key=lambda t: t.to_list())
    assert len(roots) > 1
    result = []
    for v in (roots[0], roots[-1]):
        D = v, f(E, v).sqrt()
        if mul(E, 4, D) != P:
            D = neg(D)
        assert mul(E, 4, D) == P
        result.append(D)
    assert result[0] != result[1]
    if N == 4:
        assert all(bar(bar(D)) != D for D in result)
    return result


def duplication(E, T, W):
    if T is None:
        return 1

    def g(Z):
        X = add(E, T, Z)
        if X is None or Z is None:
            raise ZeroDivisionError
        return 2 * Z[1] / (Z[0] - X[0])

    return g(W) ** 2 * g(add(E, W, W))


def pullback(E, V, P, B, phi, h4):
    def pulled(W):
        t = h4(W) * duplication(E, P, W) / duplication(V, B, phi(W))
        if t == 0:
            raise ZeroDivisionError
        return t

    return pulled


def general_ratios(E, V, K, phi, hat, power, xs, modulus):
    """Compare with a divisor built from point lists, outside the marked fiber."""
    H = next(T for T in xs if mul(E, modulus, T) is None and phi(T) is not None)
    B = phi(H)
    P = hat(B)
    assert (P is None) == (modulus == len(K))
    pulled = pullback(E, V, P, B, phi, power(P, B, modulus))
    values = {}
    for W in xs:
        Z = mul(E, 4, W)
        if Z is None:
            continue
        try:
            v = pulled(W)
            direct = small_value(E, K, P, modulus, Z, preimage=H)
            if direct != 0:
                values[Z] = v / direct
            if len(values) == 8:
                break
        except ZeroDivisionError:
            continue
    assert len(values) == 8 and len(set(values.values())) == 1


def exact_label(E, V, N, P, B, phi, x, power, xs):
    """Compute the absolute label without consulting the radical or the oracle."""
    pulled = pullback(E, V, P, B, phi, power(P, B))
    (u, r, _, _), _ = tate(E, P)
    answers = []
    for D in quarters(E, P, x, N):
        count = 0
        for W in xs:
            U = add(E, W, D)
            R = mul(E, 4, U)
            if R is None or R[0] == r:
                continue
            try:
                val = pulled(W) / pulled(U) * (u * u / (R[0] - r))
            except ZeroDivisionError:
                continue
            answers.append(val)
            count += 1
            if count == 3:
                break
        assert count == 3
    assert len(set(answers)) == 1
    return answers[0], pulled


def check_ratio(E, N, P, alpha, pulled, xs):
    """An independent check on unrelated inputs using the literal trace H_N."""
    (u, r, _, _), _ = tate(E, P)
    values = []
    seen = set()
    for W in xs:
        try:
            H = pulled(W)
            Z = mul(E, 4, W)
            if Z is None or Z in seen:
                continue
            seen.add(Z)
            a = alpha**0
            total = a
            for _ in range(1, N):
                Z = add(E, Z, P)
                if Z is None:
                    raise ZeroDivisionError
                a *= alpha * (Z[0] - r) / u**2
                total += a
            if total != 0:
                values.append(H / total)
            if len(values) == 4:
                break
        except ZeroDivisionError:
            continue
    assert len(values) == 4 and len(set(values)) == 1


def support(n):
    # Trial division is for small examples only.
    j = 2
    while n > 1:
        if n % j == 0:
            r = 1
            while n % j == 0:
                n //= j
                r *= j
            yield j, r
        j += 1


def component(E, N, P, d):
    m = N // d
    return mul(E, m * pow(m, -1, d), P)


def tate_log(E, points, p, ell, P, Q):
    """One digit. On independent points the returned candidate fails point comparison."""
    for R, Z in pairwise(points):
        try:
            W = add(E, R, Z)
            if W is None:
                continue

            def tate_digit(T, W=W, Z=Z):
                return (miller(E, ell, T, W) / miller(E, ell, T, Z)) ** ((p - 1) // ell)

            a, b = tate_digit(P), tate_digit(Q)
            if a == 0 or a == 1 or b == 0:
                continue
            assert a**ell == 1 and b**ell == 1
            return {a**i: i for i in range(ell)}[b]
        except ZeroDivisionError:
            continue
    raise AssertionError("Tate pairing failed")


def digit_log(E, points, p, ell, n, P, Q):
    R = mul(E, n // ell, P)
    t = 0
    base = 1
    while base < n:
        S = mul(E, n // (ell * base), add(E, Q, neg(mul(E, t, P))))
        if S is not None:
            if mul(E, ell, S) is not None:
                return None
            j = tate_log(E, points, p, ell, R, S)
            if mul(E, j, R) != S:
                return None
            t += base * j
        base *= ell
    assert mul(E, t, P) == Q
    return t


def sylow(V, points, p, ell, limit):
    m = len(points) + 1
    c = m
    while c % ell == 0:
        c //= ell

    def order(U):
        a = 1
        while U is not None:
            a *= ell
            assert a <= m // c
            U = mul(V, ell, U)
        return a

    for i in range(0, len(points) - 1, 2):
        X, Y = [mul(V, c, T) for T in points[i : i + 2]]
        r, s = order(X), order(Y)
        if r < s:
            X, Y, r, s = Y, X, s, r
        while s > 1:
            A, B = mul(V, r // ell, X), mul(V, s // ell, Y)
            j = tate_log(V, points, p, ell, A, B)
            if mul(V, j, A) != B:
                if r * s == m // c:
                    return mul(V, max(r // limit, 1), X), mul(V, max(s // limit, 1), Y)
                break
            Y = add(V, Y, mul(V, -j * (r // s), X))
            old = s
            s = order(Y)
            assert s < old
    raise AssertionError("Sylow generators not found")


def complement(F, x, E, N, phi, xs):
    """Small rational reconstruction of phi (1-dual(pi))/C on the C part."""
    p = int(F.characteristic())
    C = N
    while gcd(C, p - 1) > 1:
        C //= gcd(C, p - 1)
    if C == 1:
        return lambda _P: None
    t = p - len(xs)

    # 1-dual(pi) = 1 - t + pi.
    def source(Z):
        return add(E, mul(E, 1 - t, Z), bar(Z))

    n = N * (len(xs) + 1) // (C * C)
    pairs = ((mul(E, C, Z), phi(source(Z))) for Z in extension_points(F, E))
    J, _ = interp(x, n, F(1 - t) / C, pairs)
    inv = pow((N // C) * (1 - p), -1, C)
    return lambda P: J(mul(E, inv, component(E, N, P, C)))


def anchor(F, E, V, N, hat, P, xs, ys, comp):
    p = int(F.characteristic())
    B = comp(P)
    U = None
    for ell, n in support(gcd(N, p - 1)):
        while N % (n * ell) == 0:
            n *= ell
        Pn = component(E, N, P, n)
        X, Y = sylow(V, ys, p, ell, n)
        a = digit_log(E, xs, p, ell, n, Pn, hat(X))
        b = digit_log(E, xs, p, ell, n, Pn, hat(Y))
        assert a is not None and b is not None
        if a % ell == 0:
            X, Y, a, b = Y, X, b, a
        R = mul(V, pow(a, -1, n), X)
        T = add(V, Y, mul(V, -b, R))
        B = add(V, B, R)
        U = add(V, U, T)
    G = gcd(N, p - 1)
    assert hat(B) == P and hat(U) is None and mul(V, G, U) is None
    assert all(mul(V, G // ell, U) is not None for ell, _ in support(G))
    return B, U


def extend_twos(F, x, V, phi, hat, P, bound):
    """After taking the odd quotient, push the remaining two-power forward."""
    while bound > 1:
        T = mul(V, bound // 2, phi(P))
        assert T is not None and add(V, T, T) is None
        _, V1, rho, dual = represented(F, x, V, [None, T])
        phi = lambda X, rho=rho, phi=phi: rho(phi(X))
        hat = lambda X, dual=dual, hat=hat: hat(dual(X))
        V = V1
        bound //= 2
    return V, phi, hat


def marked_fixture(p, N, a, b, r, t):
    """One marked kernel. Cover mixed, partial-rational and boundary cases."""
    F = fq_default_ctx(p, 4 if N % 2 == 0 else 2, "z")
    x = fq_default_poly_ctx(F).gen()
    E = F(a), F(b)
    P = F(r), F(t)
    assert P[1] ** 2 == f(E, P[0]) and mul(E, N, P) is None
    K = [mul(E, i, P) for i in range(N)]
    assert len(set(K)) == N
    xs = list(rational(F, E))
    trace = p - len(xs)
    assert trace % p
    M = N
    while M % 2 == 0:
        M //= 2
    kind = "two"
    V, phi, hat = E, (lambda T: T), (lambda T: T)
    if M > 1:
        # Each marked fixture has at most one odd prime in G.
        kind = "split"
        R = component(E, N, P, M)
        den = gcd(2, trace)
        z = 1
        n = (4 * p - trace**2) // (den * den)

        def delta(T):
            return add(E, mul(E, 2 // den, bar(T)), mul(E, -(trace // den), T))

        s = -F(trace // den)
        m = 0
        C = M
        for ell, h in support(gcd(M, p - 1)):
            while M % (h * ell) == 0:
                h *= ell
            C //= h
            z, result = local_divisor(F, E, x, p, ell, xs)
            if z > 1:
                delta, n, s = result
            U = component(E, M, R, h)
            j = digit_log(E, xs, p, ell, h, U, delta(U))
            assert j is not None
            if j % ell == 0 and (n + j * j) % (h * ell) == 0:
                # Stable but the norm has too many ell factors.
                assert p in (311, 491)
                given = represented(F, x, E, K)
                assert check_order(F, given[1], x, p, ell, z, False) == 5
                return "given", (F, x, E, N, [given])
            m += C * pow(C, -1, h) * j
        if C > 1:
            j = (2 - trace) * pow(z * den, -1, C) % C
            assert gcd(2 * j, C) == 1
            m += (M // C) * pow(M // C, -1, C) * j
        m %= M
        assert delta(R) == mul(E, m, R)
        # Bounded trial suffices in these particular examples.
        m = next(
            v for v in (m, m - M, m + M, m - 2 * M) if gcd((n + v * v) // M, p * M) == 1
        )
        print("odd part", p, M, "divisor", z, "norm", n, "lift", m, flush=True)
        V, phi, hat = split(F, E, x, M, delta, n, s, m, xs)
    V, phi, hat = extend_twos(F, x, V, phi, hat, P, N // M)
    for ell, _ in support(gcd(M, p - 1)):
        check_order(F, V, x, p, ell, z, True)
    W, ref = velu(E, K)
    assert W == V and all(phi(Y) == ref(Y) for Y in xs)
    assert all(hat(phi(Y)) == mul(E, N, Y) for Y in xs)
    return kind, (F, x, E, N, [(K, V, phi, hat)])


def check(F, x, E, N, curves):
    p = int(F.characteristic())
    G = gcd(p - 1, N)
    count = 0
    rng = Random(42)
    xs = list(rational(F, E))
    rng.shuffle(xs)
    for K, V, phi, hat in curves:
        ys = list(rational(F, V))
        rng.shuffle(ys)
        assert len(xs) == len(ys)
        power = lift(F, E, V, N, phi, hat, [(1, 1), (2, -1)] if N == 5 else [(1, 1)])
        if (p, N) == (181, 7):
            general_ratios(E, V, K, phi, hat, power, xs, 25)
        if (p, N) == (311, 5):
            general_ratios(E, V, K, phi, hat, power, xs, 5)
        comp = complement(F, x, E, N, phi, xs)
        for i in range(1, N):
            if gcd(i, N) > 1:
                continue
            P = K[i]
            B, U = anchor(F, E, V, N, hat, P, xs, ys, comp)
            tr, (bt, ct) = tate(E, P)
            u, r, s, t = tr
            rad, direct = oracle(E, N, P, u, bt, ct)
            a4, a6 = (V[0] - E[0]) / u**4, (V[1] - E[1] + (V[0] - E[0]) * r) / u**6
            assert (a4, a6) == long_velu(K, tr, bt, ct)
            a0, h0 = exact_label(E, V, N, P, B, phi, x, power, xs)
            a1, h1 = exact_label(E, V, N, P, add(V, B, U), phi, x, power, xs)
            assert a0**N == rad == a1**N
            check_ratio(E, N, P, a0, h0, xs)
            check_ratio(E, N, P, a1, h1, xs)
            zeta = a1 / a0
            logs = {zeta**j: j for j in range(G)}
            assert len(logs) == G and zeta**G == 1
            roots = [z for z, _ in (x**N - rad).roots() if z.frobenius() == z]
            assert len(roots) == G and len({a**4 for a in roots}) == G // gcd(G, 4)
            for alpha in roots:
                R = add(V, B, mul(V, logs[alpha / a0], U))
                assert hat(R) == P
                (w1, r1, s1, y1), bc = tate(V, R)
                ch = (
                    w1 / u,
                    (r1 - r) / u**2,
                    (s1 - s) / u,
                    (y1 - t - s * (r1 - r)) / u**3,
                )
                verify_change(a4, a6, bt, ct, ch, bc)
                assert (ch, bc) == direct(alpha)
                if p == 211 and i == 1:
                    assert V == (F(123), F(91))
                    sample = {
                        1: ((169, 54), (117, 24, 58, 6), (41, 0)),
                        210: ((152, 115), (208, 2, 209, 23), (95, 0)),
                    }
                    assert (
                        tuple(tuple(map(fp, L)) for L in (R, ch, bc))
                        == sample[fp(alpha)]
                    )
                count += 1
    print("checked", p, N, G, count, flush=True)
    return count


others = [
    (211, 4, 1, 2, 208, 82),
    (181, 7, 1, 7, 91, 96),
    (193, 8, 1, 3, 14, 32),
    (421, 12, 1, 68, 241, 1),
    (311, 10, 1, 17, 23, 155),
    (431, 15, 1, 15, 34, 118),
    (491, 25, 1, 43, 9, 205),
]
if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    totals = {"split": 0, "two": 0, "given": 0}
    for c in cases:
        found, given = ordinary_fixture(*c)
        if found[-1]:
            totals["split"] += check(*found)
        if given[-1]:
            totals["given"] += check(*given)
    for c in others:
        kind, fixture = marked_fixture(*c)
        totals[kind] += check(*fixture)
    print(totals)
    assert totals == {"split": 262, "two": 36, "given": 314}
