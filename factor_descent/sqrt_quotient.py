"""Exact normalized odd-degree Vélu quotient using square-root index systems.

Given a point S and kernel generator V of known odd order d, quotient_fast
returns (codomain, image of S). The ground field has odd prime characteristic
prime to d. The product and multipoint backend is supplied by fast_poly.py.
"""

from math import isqrt

from fast_poly import PolyOps
from curve import Curve


def scalar_jet_product(left, right, p):
    """Multiply truncated scalar power series through degree three."""
    return [sum(left[j] * right[k-j] for j in range(k+1)) % p
            for k in range(4)]


def polynomial_jet_product(left, right, ops):
    """Multiply truncated power series whose coefficients are polynomials."""
    out = []
    for k in range(4):
        coeff = []
        for j in range(k+1):
            coeff = ops.add(coeff, ops.mul(left[j], right[k-j]))
        out.append(coeff)
    return out


def combine_balanced(jets, ops):
    while len(jets) > 1:
        merged = [polynomial_jet_product(jets[j], jets[j+1], ops)
                  for j in range(0, len(jets)-1, 2)]
        if len(jets) % 2:
            merged.append(jets[-1])
        jets = merged
    return jets[0]


def kernel_product_jet(curve, baby_x, giant_x, tail_x, x_coordinate, ops):
    """Return h(X+z) or reversed h(1/z), up to a nonzero scalar.

    h is the kernel polynomial for pairs of nonzero opposite points.
    x_coordinate=None means the reversed polynomial at infinity.
    All factors use polynomial coefficients in the giant abscissa.
    """
    p = curve.p
    a = (curve.a1**2 + 4*curve.a2) * pow(4, -1, p) % p
    b = (curve.a1*curve.a3 + 2*curve.a4) * pow(2, -1, p) % p
    c = (curve.a3**2 + 4*curve.a6) * pow(4, -1, p) % p
    x = x_coordinate
    jets = []
    for u in baby_x:
        # (u-v)^2 (Z-x(U+V))(Z-x(U-V)) = D Z² + L Z + M.
        leading = [u*u % p, -2*u % p, 1]
        linear = [-2*(b*u+2*c) % p, -2*(u*u+2*a*u+b) % p, -2*u % p]
        const = [(b*b-4*c*(u+a)) % p, (-2*b*u-4*c) % p, u*u % p]
        if x is None:
            jets.append([leading, linear, const, []])
        else:
            value = [(leading[i]*x*x+linear[i]*x+const[i]) % p for i in range(3)]
            first = [(2*leading[i]*x+linear[i]) % p for i in range(3)]
            jets.append([value, first, leading, []])

    total = [1,0,0,0]
    if jets and giant_x:
        polys = combine_balanced(jets, ops)
        values = ops.evaluate_many(polys, giant_x)
        for coeffs in zip(*values):
            total = scalar_jet_product(total, coeffs, p)

    for u in tail_x:
        factor = [1, -u, 0, 0] if x is None else [x-u, 1, 0, 0]
        total = scalar_jet_product(total, factor, p)
    return total


def odd_abscissas(curve, generator, first, stride, count):
    if count == 0:
        return []
    point = curve.mul(generator, first)
    jump = curve.mul(generator, stride)
    out = []
    for _ in range(count):
        out.append(point[0])
        point = curve.add(point, jump)
    return out


def normalized_power_sums(jet, p):
    """For jet[0] prod(1 + u z), return ∑u, ∑u², ∑u³."""
    scale = pow(jet[0], -1, p)
    e1, e2, e3 = (v*scale % p for v in jet[1:])
    return e1, (e1*e1-2*e2) % p, (e1**3-3*e1*e2+3*e3) % p


def quotient_fast(E, S, V, d):
    """Return the normalized quotient E/<V> and the image of S.

    V must have exact odd order d≥3. S=None or an S inside the kernel maps
    to infinity. The algorithm never enumerates the full kernel.
    """
    if d < 3 or not d % 2 or d % E.p == 0 or E.p == 2:
        raise ValueError("requires odd d ≥ 3 coprime to an odd characteristic")
    p = E.p
    h = (d-1)//2
    # Odd exponents 1,3,...,d−2 meet each pair ±T exactly once. Giant
    # centers 2b,6b,... plus or minus baby exponents cover 1..4bg−1.
    b = max(1, isqrt((d-1)//4))
    g = (d-1)//(4*b)
    baby = odd_abscissas(E, V, 1, 2, b) if g else []
    giant = odd_abscissas(E, V, 2*b, 4*b, g)
    tail = odd_abscissas(E, V, 4*b*g+1, 2, h-2*b*g)
    ops = PolyOps(p)
    infinity = kernel_product_jet(E, baby, giant, tail, None, ops)
    neg_s1, s2, neg_s3 = normalized_power_sums(infinity, p)
    s1, s3 = -neg_s1, -neg_s3
    b2 = E.a1**2 + 4*E.a2
    b4 = E.a1*E.a3 + 2*E.a4
    b6 = E.a3**2 + 4*E.a6
    t = 6*s2+b2*s1+b4*h
    w = 10*s3+2*b2*s2+3*b4*s1+b6*h
    codomain = Curve(p,E.a1,E.a2,E.a3,(E.a4-5*t)%p,(E.a6-b2*t-7*w)%p)
    if S is None:
        return codomain, None

    x, y = S
    finite = kernel_product_jet(E, baby, giant, tail, x, ops)
    if not finite[0]:
        return codomain, None
    r1,r2,r3 = normalized_power_sums(finite,p)
    f = 4*x**3+b2*x*x+2*b4*x+b6
    t_at_x = 6*x*x+b2*x+b4
    # With s=x-u, t(u)/s+f(u)/s² = f(x)/s²−t(x)/s+2s.
    image_x = (x+f*r2-t_at_x*r1+2*(h*x-s1)) % p
    derivative = (1+3*t_at_x*r2-2*f*r3-(12*x+b2)*r1+2*h) % p
    image_y = ((2*y+E.a1*x+E.a3)*derivative-E.a1*image_x-E.a3)*pow(2,-1,p) % p
    return codomain, (image_x, image_y)
