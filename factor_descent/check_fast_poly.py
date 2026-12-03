"""Deterministic checks against ordinary convolution, Horner and flat products."""

from random import Random

from fast_poly import PolyOps


def trimmed(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def product_ref(a, b, p):
    if not a or not b:
        return []
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            c[i + j] += ai * bj
    return trimmed([v % p for v in c])


def horner(a, x, p):
    v = 0
    for ai in reversed(a):
        v = (v * x + ai) % p
    return v


def main():
    rng = Random(907211)
    cases = 0
    for p in [2, 3, 97, 65537, 2**127 - 1, 2**255 - 19]:
        arithmetic = PolyOps(p)
        assert arithmetic.evaluate_many([], [0]) == []
        assert arithmetic.evaluate_many([[], [0, 0]], []) == [[], []]
        for m, n in [(0, 0), (1, 5), (4, 90), (17, 19), (100, 80), (301, 310)]:
            a = [rng.randrange(-2*p, 2*p) for _ in range(m)] + [0, p]
            b = [rng.randrange(-2*p, 2*p) for _ in range(n)] + [0]
            assert arithmetic.mul(a, b) == product_ref(a, b, p)
            diff = arithmetic.sub(arithmetic.add(a, b), b)
            assert diff == trimmed([v % p for v in a])
            derivative = trimmed([i * a[i] % p for i in range(1, len(a))])
            assert arithmetic.derivative(a) == derivative
            cases += 1
        xs = [rng.randrange(-p, p) for _ in range(130)]
        xs.extend([0, p, -p, xs[0], xs[-1]])
        polys = [[], [1], [0, 0]] + [[rng.randrange(p) for _ in range(n)]
                                      for n in [7, 72, 99, 131, 260, 510]]
        expected = [[horner(f, x, p) for x in xs] for f in polys]
        assert arithmetic.evaluate_many(polys, xs) == expected
        cases += len(polys)
    print(f'{cases} polynomial test cases passed, including repeated abscissas and 255-bit p.')


if __name__ == '__main__':
    main()
