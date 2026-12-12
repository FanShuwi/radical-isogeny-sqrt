"""Shared small-field arithmetic and direct checks for the selected-root notes.

Uses python-flint 0.9.0. Short models are pairs (A,B), affine points are
(x,y), and infinity is None. These tests may expand high-degree maps.
"""


def neg(P):
    return None if P is None else (P[0], -P[1])


def scale(u, P):
    return None if P is None else (u**2 * P[0], u**3 * P[1])


def bar(P):
    return None if P is None else tuple(z.frobenius() for z in P)


def add(E, P, Q):
    if P is None or Q is None:
        return Q if P is None else P
    if P == neg(Q):
        return None
    x, y = P
    z, w = Q
    s = (3 * x * x + E[0]) / (2 * y) if P == Q else (w - y) / (z - x)
    r = s * s - x - z
    return r, s * (x - r) - y


def mul(E, n, P):
    if n < 0:
        return mul(E, -n, neg(P))
    R = None
    for bit in bin(n)[2:]:
        R = add(E, R, R)
        if bit == "1":
            R = add(E, R, P)
    return R


def f(E, x):
    return x**3 + E[0] * x + E[1]


def elems(F):
    p = int(F.characteristic())
    # Mixed-degree checks may use a quadratic extension of the working field.
    if F.degree() == 4:
        w = F(2).sqrt()
        assert w**p != w and w ** (p * p) == w
        for b in range(p):
            for a in range(p):
                yield F(a) + b * w
        return
    for b in range(p):
        for a in range(p):
            yield F([a, b])


def points(F, E):
    for x in elems(F):
        y2 = f(E, x)
        if y2.is_square():
            y = y2.sqrt()
            if F.degree() == 2 or y.frobenius(2) == y:
                yield x, y


def divpoly(E, x, index, modulus=None):
    """psi_n with the factor 2*y removed for even indices. Also works on scalars."""
    a, b = E
    Y4 = (4 * f(E, x)) ** 2
    one = x**0
    seeds = (
        0 * one,
        one,
        one,
        3 * x**4 + 6 * a * x * x + 12 * b * x - a * a,
        2
        * (
            x**6
            + 5 * a * x**4
            + 20 * b * x**3
            - 5 * a * a * x * x
            - 4 * a * b * x
            - 8 * b * b
            - a**3
        ),
    )

    values = dict(enumerate(seeds))

    # A stack avoids retaining a recursive closure over FLINT objects.
    pending = [index]
    while pending:
        n = pending[-1]
        if n in values:
            pending.pop()
            continue
        m = n // 2
        deps = range(m - 1 if n % 2 else m - 2, m + 3)
        missing = [i for i in deps if i not in values]
        if missing:
            pending.extend(missing)
            continue
        d = values
        if n % 2:
            u, v = d[m + 2] * d[m] ** 3, d[m - 1] * d[m + 1] ** 3
            w = u - Y4 * v if m % 2 else Y4 * u - v
        else:
            w = d[m] * (d[m + 2] * d[m - 1] ** 2 - d[m - 2] * d[m + 1] ** 2)
        values[n] = w % modulus if modulus is not None else w
    return values[index]


def kernels(E, x, n):
    """Cyclic subgroups in the fixtures, which have rational n-torsion."""
    if n == 1:
        yield [None]
        return
    g = divpoly(E, x, n)
    if n % 2 == 0:
        g *= f(E, x)
    seen = set()
    for r in sorted((r for r, _ in g.roots()), key=lambda z: z.to_list()):
        P = r, f(E, r).sqrt()
        if P in seen:
            continue
        K = [None]
        for _ in range(n):
            K.append(add(E, K[-1], P))
        assert K[-1] is None
        if None in K[1:-1]:
            continue
        seen.update(K)
        yield K[:-1]


def velu(E, K):
    a, b = E
    A = a - 5 * sum(3 * X**2 + a for X, Y in K[1:])
    B = b - 7 * sum(5 * X**3 + 3 * a * X + 2 * b for X, Y in K[1:])

    def evaluate(P):
        if P in K:
            return None
        x, y = P
        for Q in K[1:]:
            z, w = add(E, P, Q)
            x, y = x + z - Q[0], y + w - Q[1]
        return x, y

    return (A, B), evaluate


def small_maps(E, x, n, target):
    """One map per sign, including extra automorphisms for j=0 and 1728."""
    a, b = target
    for K in kernels(E, x, n):
        (A, B), v = velu(E, K)
        g = (A * x**4 - a).gcd(B * x**6 - b)
        roots = sorted((u for u, _ in g.roots()), key=lambda u: u.to_list())
        for u in roots:
            if u.to_list() < (-u).to_list():
                yield K, u, lambda Z, u=u, v=v: scale(u, v(Z))


def interpolate(F, E, x, degree, fn):
    """Test-only exact rational reconstruction of x(fn)."""
    m, r = x**0, 0 * x
    for Z in points(F, E):
        W = fn(Z)
        if W is None:
            continue
        u = Z[0]
        r += m * ((W[0] - r(u)) / m(u))
        m *= x - u
        if m.degree() == 2 * degree:
            break
    assert m.degree() == 2 * degree
    s, t = 0 * x, x**0
    while r.degree() > degree:
        q, w = divmod(m, r)
        m, r, s, t = r, w, t, s - q * t
    assert r.degree() == degree and t.degree() == degree - 1
    return r, t


def from_kernel(E, x, k):
    """k = product (x - x(T)) counting every nonidentity kernel point."""
    a, b = E
    h = k.degree() + 1
    c1, c2, c3 = (k[h - 1 - i] if h > i else 0 for i in range(1, 4))
    s1 = -c1
    s2 = -c1 * s1 - 2 * c2
    s3 = -c1 * s2 - c2 * s1 - 3 * c3
    V = a - 5 * (3 * s2 + (h - 1) * a), b - 7 * (5 * s3 + 3 * a * s1 + 2 * (h - 1) * b)
    # x' = h*x - s1 - f' k'/k - 2 f (k'/k)'
    g = f(E, x)
    v = k.derivative()
    d = k * k
    r = (h * x - s1) * d - g.derivative() * v * k - 2 * g * (v.derivative() * k - v * v)
    ry = r.derivative() * d - r * d.derivative()

    def evaluate(P):
        if P is None or k(P[0]) == 0:
            return None
        t, w = P
        z = d(t)
        return r(t) / z, w * ry(t) / z**2

    return V, evaluate


def split(F, E, x, p, order, g, data):
    """Recover the H-kernel from dual(gamma) = R - S o Frob by rational maps."""
    n, u, C, m, v, J, t = data
    a, b, c, d, h = g

    def norm(i, j):
        return i * i + t * i * j + n * j * j

    def R(Z):
        return add(E, mul(E, a + b * t, Z), mul(E, -b, C(Z)))

    A, B = interpolate(F, E, x, norm(a, b), R)
    if not (c or d):
        den = B.monic()
    else:
        # S = (c + d*C) W where J = W Frob. Evaluation here is over F_(p^2).
        def S(Z):
            W = J(bar(Z))
            return add(E, mul(E, c, W), mul(E, d, C(W)))

        G, H = interpolate(F, bar(E), x, m * norm(c, d), S)
        # The y-coordinate multipliers are derivatives divided by differentials.
        U = (A.derivative() * B - A * B.derivative()) / (a + b * (t - 1 / u))
        V = (G.derivative() * H - G * H.derivative()) * (v / (c + d / u))
        G, H, V = [y.inflate(p) for y in (G, H, V)]
        V *= f(E, x) ** ((p - 1) // 2)
        diff = A * H - B * G
        slope = U * H**2 + V * B**2
        den = (diff * B * H) ** 2
        num = f(E, x) * slope**2 - (A * H + B * G) * diff**2 * B * H
        den = (den // den.gcd(num)).monic()
    assert den.degree() == order * h - 1
    hden = divpoly(E, x, h, den) ** 2
    if h % 2 == 0:
        hden *= f(E, x) * 4
    k = den.gcd(hden).monic()
    assert k.degree() == h - 1
    return from_kernel(E, x, k)


def recover_maps(F, E, x, p, N, R, g, data):
    """Recover the degree-R quotient and the dual of its complement."""
    n, u, C, m, _, J, t = data
    a, b, c, d, h = g

    def gamma(Z):
        V = J(Z)
        return add(
            E,
            add(E, mul(E, a, Z), mul(E, b, C(Z))),
            add(E, mul(E, c, V), mul(E, d, C(V))),
        )

    assert R * h == a * a + t * a * b + n * b * b + p * m * (
        c * c + t * c * d + n * d * d
    )
    W, mu = split(F, E, x, p, R, g, data)
    # mu is normalized. dual(chi) has differential d(gamma)/h.
    lam = (a + b / u) / h
    V0 = W[0] * lam**4, W[1] * lam**6

    def chi_dual(Z):
        return scale(lam, mu(Z))

    def phi_r(Z):
        # Only used on N-torsion.
        return mul(V0, pow(h, -1, N), chi_dual(gamma(Z)))

    return V0, chi_dual, phi_r


def chord(E, P, Q, Z):
    """Miller line quotient, with leading coefficient one at infinity."""
    if P is None or Q is None:
        return 1
    if P == neg(Q):
        return Z[0] - P[0]
    x, y = P
    z, w = Q
    s = (3 * x * x + E[0]) / (2 * y) if P == Q else (w - y) / (z - x)
    return (y + s * (Z[0] - x) - Z[1]) / (Z[0] + x + z - s * s)


def miller(E, m, P, Z):
    Q, w = P, 1
    for bit in bin(m)[3:]:
        w = w * w * chord(E, Q, Q, Z)
        Q = add(E, Q, Q)
        if bit == "1":
            w *= chord(E, Q, P, Z)
            Q = add(E, Q, P)
    return w


def small_value(E, K, U, order, Z, preimage=None):
    """Compute h from ker f=K, U=dual(f)(T) and, optionally, a preimage of T."""
    H = neg(preimage) if preimage is not None else mul(E, -pow(len(K), -1, order), U)

    def lines(S):
        Q, w = None, Z[0] ** 0
        for R in S:
            w *= chord(E, Q, R, Z)
            Q = add(E, Q, R)
        return w

    return lines([add(E, H, X) for X in K]) / lines([neg(U)] + K)


def tate(E, P):
    r, t = P
    s = (3 * r * r + E[0]) / (2 * t)
    u = 2 * t / (3 * r - s * s)
    return (u, r, s, t), ((s * s - 3 * r) / u**2, 1 - 2 * s / u)


def oracle(E, order, P, u, b, c):
    """Decru 2026/2595, eqs. (6)-(9) via the original division polynomials."""

    def W(i):
        v = divpoly(E, P[0], i)
        return v * (1 if i % 2 else 2 * P[1]) / u ** (i * i - 1)

    w = [W(i) for i in range(order + 3)]
    assert w[2] == -b and w[order] == 0

    def direct(alpha):
        def summands(k):
            return [
                (-alpha) ** (k * i) * w[i + k] / (w[i] * w[k]) for i in range(1, order)
            ]

        A, B, C = map(summands, (1, 2, 3))
        d, e, g = map(sum, (A, B, C))
        v = sum(a * a for a in A)
        w12 = sum(a * t for a, t in zip(A, B))
        scale = 1 + 3 * d - g
        s = 2 * d - e
        r = (d + e) * (1 - g) + 3 * (d * d - v) / 2 - w12
        t = (scale * (3 * r - b - (1 - c) * s - s * s) + b - (1 - c) * r) / 2
        return (scale, r, s, t), (
            (b + (1 - c) * s + s * s - 3 * r) / scale**2,
            1 - (1 - c + 2 * s) / scale,
        )

    return (-1) ** (order + 1) * w[order - 2] / (b * w[order - 1]), direct


def long_velu(K, change, b, c):
    """Compute the two new long-model coefficients directly in Tate coordinates."""
    u, r, s, t = change
    a1, a2, a3 = 1 - c, -b, -b
    V, W = 0, 0
    for i in range(1, len(K) // 2 + 1):
        X, Y = K[i]
        x, y = (X - r) / u**2, (Y - t - s * (X - r)) / u**3
        dx = 3 * x * x + 2 * a2 * x - a1 * y
        dy = -2 * y - a1 * x - a3
        v = dx if dy == 0 else 2 * dx - a1 * dy
        V += v
        W += dy * dy + x * v
    return -5 * V, -(a1 * a1 + 4 * a2) * V - 7 * W


def verify_change(a4, a6, b, c, change, params):
    u, r, s, t = change
    B, C = params
    a1, a2, a3 = 1 - c, -b, -b
    assert u * (1 - C) == a1 + 2 * s
    assert -u * u * B == a2 - s * a1 + 3 * r - s * s
    assert -(u**3) * B == a3 + r * a1 + 2 * t
    assert a4 - s * a3 + 2 * r * a2 - (t + r * s) * a1 + 3 * r * r - 2 * s * t == 0
    assert a6 + r * a4 + r * r * a2 + r**3 - t * a3 - r * t * a1 - t * t == 0


def compare(E, K, V, phi_Q, P, N, B, alpha0, zeta, x, witness=None):
    """Compare a computed fibre parametrization to the direct radical oracle."""
    (w, r, s, y), (bt, ct) = tate(E, P)
    a4, a6 = (V[0] - E[0]) / w**4, (V[1] - E[1] + (V[0] - E[0]) * r) / w**6
    assert (a4, a6) == long_velu(K, (w, r, s, y), bt, ct)
    rad, direct = oracle(E, N, P, w, bt, ct)
    logs = {zeta**i: i for i in range(N)}
    assert len(logs) == N and zeta**N == 1 and alpha0**N == rad
    roots = (x**N - rad).roots()
    assert len(roots) == N
    U, dualphi = velu(V, [mul(V, i, phi_Q) for i in range(N)])
    assert U == (E[0] * N**4, E[1] * N**6)
    for root, mult in roots:
        assert mult == 1 and root.frobenius(2) == root
        k = logs[root / alpha0]
        R = add(V, B, mul(V, k, phi_Q))
        assert scale(root**0 / N, dualphi(R)) == P
        (w1, r1, s1, y1), pars = tate(V, R)
        change = w1 / w, (r1 - r) / w**2, (s1 - s) / w, (y1 - y - s * (r1 - r)) / w**3
        verify_change(a4, a6, bt, ct, change, pars)
        assert (change, pars) == direct(root), (root, R, change, pars, direct(root))
        if witness is not None and root == witness[0]:
            assert (R, pars) == witness[1:]
    if witness is not None:
        assert witness[0] ** N == rad
    return len(roots)
