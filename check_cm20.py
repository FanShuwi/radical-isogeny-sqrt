"""Signed checks for cm20.md over F_p[z]/(z^2-5). Run with assertions."""

from itertools import product
from math import gcd

from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_mat

from selected_checks import (
    add,
    bar,
    chord,
    compare,
    divpoly,
    from_kernel,
    kernels,
    miller,
    mul,
    neg,
    points,
    recover_maps,
    scale,
    small_maps,
    small_value,
    tate,
    velu,
)


def fixture(p, ell):
    F = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)([-5, 0, 1]), var="z")
    x = fq_default_poly_ctx(F).gen()
    j = 632000 + 282880 * F.gen()
    a = j / (1728 - j)
    w = F.gen() if p == 197 else F(1)
    E = 3 * a * w**2, 2 * a * w**3
    assert (p + 1) % ell == 0 and (p + 1) % ell**2 != 0
    # Each quadratic factor is a full 5-line modulo sign: Frobenius is
    # scalar +/-2 on E[5] in these two fields. Its points need not be rational.
    z = (-F(1) / 5).sqrt()
    for h, exponent in divpoly(E, x, 5).factor()[1]:
        assert h.degree() == 2 and exponent == 1
        D, xi0 = from_kernel(E, x, h**2)
        if (z**4 * D[0], z**6 * D[1]) == E:
            break
    else:
        raise AssertionError("no norm-five map")
    L, v, W = next(small_maps(bar(E), x, 2, E))

    def xi(A):
        return scale(z, xi0(A))

    def eta(A):
        return W(bar(A))

    return F, x, E, h, L, (5, z, xi, 2, v, eta, 0)


def projector(E, p, ell, K, lines, maps):
    """Solve on each possible complement and prefer a small fully mixed lift."""
    P = K[1]
    choices = []
    for L in lines:
        if P in L:
            continue
        Q = L[1]
        table = {add(E, K[i], L[j]): (i, j) for i, j in product(range(ell), repeat=2)}
        assert len(table) == ell**2
        M = nmod_mat([list(table[f(P)] + table[f(Q)]) for f in maps], ell).transpose()
        s = [int(row[3]) for row in M.inv().tolist()]
        a, b, c, d = ((r + ell // 2) % ell - ell // 2 for r in s)
        for shift in (0, 1, -1, 2):
            r = a + shift * ell
            norm = r * r + 5 * b * b + 2 * p * (c * c + 5 * d * d)
            assert norm % ell == 0
            if gcd(norm // ell, p * ell) == 1:
                choices.append(
                    (
                        (not all((r, b, c, d)), norm),
                        (r, b, c, d, norm // ell),
                        Q,
                        list(table),
                    )
                )
                break
    _, g, Q, basis = min(choices, key=lambda u: u[0])
    assert all(g)
    return g, Q, basis


def moving(E, X, Y, P):
    if X is None or Y is None or X == neg(Y):
        raise ZeroDivisionError
    # The moving line is monic in y, the fixed line is monic at infinity.
    r = -chord(E, X, Y, P)
    if r == 0:
        raise ZeroDivisionError
    return r


def labels(F, E, p, ell, h, L, maps, dual, P, Q):
    _, xi, eta, _ = maps

    def five(Y, Z):
        U = mul(E, -pow(5, -1, ell), xi(Y))
        R = add(E, Z, neg(U))
        if Z is None or R is None:
            raise ZeroDivisionError
        return h(R[0]) / h(Z[0]) * miller(E, 5, U, Z)

    def two_frob(Y, Z):
        R = eta(Y)
        return small_value(bar(E), L, neg(bar(R)), ell, bar(Z)) * miller(E, p, R, Z)

    def value(Z):
        if Z is None or eta(Z) is None:
            raise ZeroDivisionError

        def join(A, B):
            X, U, f = A
            Y, V, g = B
            return (
                add(E, X, Y),
                add(E, U, V),
                f * g * chord(E, U, V, Z) / moving(E, X, Y, P),
            )

        fields = (
            lambda Y, Z: F(1),
            five,
            two_frob,
            lambda Y, Z: five(Y, eta(Z)) * two_frob(neg(xi(Y)), Z),
        )
        total = None
        for i, (a, f, k) in enumerate(zip(dual, maps, fields)):
            if a == 0:
                continue
            T = P if a > 0 else neg(P)
            leaf = (
                f(Z) if a > 0 else neg(f(Z)),
                f(T) if i == 0 else neg(f(T)),
                k(T, Z),
            )
            block = leaf
            for bit in bin(abs(a))[3:]:
                block = join(block, block)
                if bit == "1":
                    block = join(block, leaf)
            total = block if total is None else join(total, block)
        X, U, r = total
        assert U is None
        if r == 0:
            raise ZeroDivisionError
        return X, r

    def absolute(X):
        vals = []
        for Z in points(F, E):
            try:
                Y, c = value(Z)
                R, d = value(add(E, X, Z))
                assert R == add(E, Y, neg(P))
                vals.append(moving(E, neg(P), Y, P) * d / c)
                if len(vals) == 2:
                    assert vals[0] == vals[1]
                    return vals[0]
            except ZeroDivisionError:
                continue
        raise AssertionError("insufficient regular offsets")

    (u, _, _, _), (b, _) = tate(E, P)
    y0 = absolute(neg(P))
    return y0 / (b * u), absolute(add(E, neg(P), Q)) / y0


def run(p, ell):
    F, x, E, h, L, data = fixture(p, ell)
    _, _, xi, _, _, eta, _ = data
    maps = (lambda A: A, xi, eta, lambda A: xi(eta(A)))
    lines = list(kernels(E, x, ell))
    assert len(lines) == ell + 1
    count = neither = dual_checks = witness_checks = 0
    for K in lines:
        g, Q, torsion = projector(E, p, ell, K, lines, maps)
        a, b, c, d, _ = g
        dual = (a, -b, -c, -d)
        V, chi_hat, phi = recover_maps(F, E, x, p, ell, ell, g, data)
        D, raw = velu(E, K)
        assert V == D
        U = phi(Q)
        assert U and U == raw(Q)
        _, back = velu(V, [mul(V, i, U) for i in range(ell)])

        def f(X, dual=dual):
            R = None
            for coeff, fn in zip(dual, maps):
                R = add(E, R, mul(E, coeff, fn(X)))
            return R

        assert f(K[1]) == K[1] and f(Q) is None
        for X in torsion:
            assert xi(xi(X)) == mul(E, -5, X) and eta(eta(X)) == mul(E, -2 * p, X)
            assert xi(eta(X)) == neg(eta(xi(X)))
            assert raw(X) == phi(X)
            assert scale(F(1) / ell, back(chi_hat(X))) == f(X)
            dual_checks += 1
        step = neg(chi_hat(Q))
        assert step is not None and mul(V, ell, step) is None
        for P in K[1:]:
            witness = None
            if p == 197 and P == (F([103, 35]), F([76, 57])):
                witness = (
                    F([30, 28]),
                    (F([134, 102]), F([101, 84])),
                    (F([106, 5]), F([108, 43])),
                )
                witness_checks += 1
            alpha, zeta = labels(F, E, p, ell, h, L, maps, dual, P, Q)
            count += compare(E, K, V, step, P, ell, chi_hat(P), alpha, zeta, x, witness)
            if xi(P) not in K and eta(P) not in K:
                neither += ell
    assert witness_checks == int(p == 197)
    assert dual_checks == ell**2 * (ell + 1)
    assert count == ell * (ell**2 - 1)
    assert neither == (1320 if p == 197 else 168)
    print(
        p,
        ell,
        "lines",
        len(lines),
        "signed",
        count,
        "neither",
        neither,
        "dual",
        dual_checks,
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    run(197, 11)
    run(797, 7)
