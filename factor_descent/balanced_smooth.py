"""Balanced algorithm for a complete fixed-smooth selected radical step.

The provided factors can be in any order. A leaf enumerates its kernel, so this
version targets bounded factors. Its input and output match radical_fast.full_step.
The leaf and the transportation of each carried point/cocycle use O_B(1) field
operations if every factor is at most B. A balanced tree on k factors costs
O_B(log N log(k+1)), counting construction of the left-subtree generators.
"""

from math import gcd, prod

from jet_chain import at_origin, compose, leading, power, quotient_step
from radical_fast import radicand
from curve import Curve


def _leaf(E, U, active, degree, carried):
    """Remove the active kernel and descend every surviving point and multiplier."""
    p = E.p
    terms = [active]
    for _ in range(2, degree):
        terms.append(compose(E, U, terms[-1], active))
    kernel = [point for point, scalar in terms]
    first, second, third = [
        sum(column) % p
        for column in zip(*(at_origin(E, U, point, scalar) for point, scalar in terms))
    ]

    # The active point lies in its own kernel; only the curve is needed here.
    F, _ = quotient_step(E, active[0], kernel)
    x, y = E.neg(U)
    r = (x - second + first * first) % p
    t = E.div(2*y + E.a1*(x-r) - third + 3*first*second - 2*first**3, 2)

    transported = []
    for point, scalar in carried:
        # Ancestor records have order strictly larger than this leaf's degree.
        # The subgroup trace G is regular and nonzero at these points.
        value = 1
        for V, weight in terms:
            order, lead = leading(E, U, V, point)
            if order < 0:
                raise ArithmeticError("unexpected pole at a carried point")
            if order == 0:
                value += weight * lead
        value %= p
        _, image = quotient_step(E, point, kernel)
        if value == 0 or image is None:
            raise ArithmeticError("a carried multiplier or point vanished")
        transported.append((image, scalar * value % p))
    return F, F.neg((r, t)), transported


def _walk(E, U, active, carried, factors):
    if len(factors) == 1:
        return _leaf(E, U, active, factors[0], carried)
    middle = len(factors) // 2
    right_factors = factors[middle:]
    left_active = power(E, U, active, prod(right_factors))
    # The parent generator is retained as the last carried record only while
    # processing the left half. Its transported value generates the right half.
    E, U, survivors = _walk(E, U, left_active, [*carried, active], factors[:middle])
    right_active = survivors.pop()
    return _walk(E, U, right_active, survivors, right_factors)


def full_step(b, c, p, factors, alpha):
    """Return the normalized quotient, selected point, Tate parameters and change."""
    factors = tuple(factors)
    n = prod(factors)
    if p < 5 or n < 4 or gcd(n, p) != 1 or any(f < 2 for f in factors):
        raise ValueError("requires a prime p>=5 and factors >=2 with product N>=4 prime to p")
    E = Curve(p, (1-c) % p, -b % p, -b % p)
    P = (0, 0)
    if not E.nonsingular() or E.mul(P, n) is not None:
        raise ValueError("invalid input Tate curve or order")
    if pow(alpha, n, p) != radicand(b, c, p, n):
        raise ValueError("alpha does not satisfy the defining root equation")

    E, U, _ = _walk(E, E.neg(P), (P, b*alpha % p), [], factors)
    r, t = E.neg(U)
    s = E.div(3*r*r + 2*E.a2*r + E.a4 - E.a1*t, 2*t + E.a1*r + E.a3)
    a2 = (E.a2 - s*E.a1 + 3*r - s*s) % p
    a3 = (E.a3 + r*E.a1 + 2*t) % p
    u = E.div(a3, a2)
    return {
        "curve": (E.a1, E.a2, E.a3, E.a4, E.a6),
        "point": (r, t),
        "tate": (E.div(-a2, u*u), (1-E.div(E.a1 + 2*s, u)) % p),
        "change": (u, r, s, t),
        "alpha": alpha % p,
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("p", "b", "c", "alpha"):
        parser.add_argument("--" + name, type=int, required=True)
    parser.add_argument("--factors", nargs="+", type=int, required=True)
    args = parser.parse_args()
    print(full_step(args.b, args.c, args.p, args.factors, args.alpha))
