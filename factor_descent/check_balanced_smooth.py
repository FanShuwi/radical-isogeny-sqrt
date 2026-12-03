"""Compare complete dictionaries from balanced and chronological algorithms."""

from math import prod
from time import perf_counter

from balanced_smooth import full_step
from radical_fast import full_step as chronological, radicand
from curve import Curve
from power_two_step import full_step as two_power


def main():
    fixtures = [
        (719, 23, 591, [2, 2, 3], [303, 416]),
        (719, 556, 165, [2, 3, 5], [357, 362]),
        (719, 669, 137, [2, 2, 3, 5], [80, 639]),
        (719, 57, 476, [2, 2, 2, 3, 3], [38, 681]),
        (719, 672, 237, [2, 3, 3, 5], [100, 619]),
        (719, 185, 157, [2, 2, 2, 3, 5], [87, 632]),
        (719, 439, 52, [2, 2, 3, 3, 5], [275, 444]),
        (719, 690, 60, [2, 2, 2, 3, 3, 5], [342, 377]),
        (2**31-1, 54588705, 1342468196, [2]*30, [984167975, 1163315672]),
    ]
    total = 0
    for p, b, c, factors, alphas in fixtures:
        n = prod(factors)
        orders = sorted(set([
            tuple(factors),
            tuple(reversed(factors)),
            tuple(factors[::2] + factors[1::2]),
        ]))
        ts = perf_counter()
        for alpha in alphas:
            expected = chronological(b, c, p, factors, alpha)
            if n == 2**30:
                independent = two_power(p, b, c, n, alpha)
                assert all(expected[k] == independent[k] for k in ("curve", "point", "tate", "change"))
            for sequence in orders:
                assert full_step(b, c, p, sequence, alpha) == expected, (p, n, alpha, sequence)
                total += 1
        print(f"N={n}: {len(alphas)} roots, {len(orders)} orderings; {perf_counter()-ts:.4f}s", flush=True)
    print(f"{total} complete comparisons passed.")


def large_mersenne(bits):
    # For these two known Mersenne primes E:y²=x³+x has p+1 points;
    # its only nonidentity rational point of order two makes that group cyclic.
    p = 2**bits - 1
    n = (p + 1) // 2
    E = Curve(p, 0, 0, 0, 1)
    for x in range(2, 100):
        rhs = (x**3 + x) % p
        y = pow(rhs, (p+1)//4, p)
        if y*y % p != rhs:
            continue
        P = E.mul((x, y), 2)
        if P is not None and E.mul(P, n//2) is not None:
            break
    else:
        raise AssertionError("fixture generator not found")
    x, y = P
    double_x = E.mul(P, 2)[0]
    scale = E.div(2*y, x-double_x)
    b = E.div(double_x-x, scale*scale)
    c = (1-E.div(2*E.div(3*x*x+1, 2*y), scale)) % p
    rho = radicand(b, c, p, n)
    root = pow(rho, pow(n, -1, (p-1)//2), p)
    assert pow(root, n, p) == rho
    for alpha in (root, p-root):
        E.add.cache_clear()
        start = perf_counter()
        result = full_step(b, c, p, [2]*(bits-1), alpha)
        elapsed = perf_counter()-start
        independent = two_power(p, b, c, n, alpha)
        assert all(result[k] == independent[k] for k in ("curve", "point", "tate", "change", "alpha"))
        if bits == 127:
            E.add.cache_clear()
            assert result == chronological(b, c, p, [2]*(bits-1), alpha)
        print(f"N=2^{bits-1}: balanced evaluation {elapsed:.3f}s; independent quadratic fibre agrees.",
              flush=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--large", action="store_true", help="also check both branches at 2^126 and 2^520")
    args = parser.parse_args()
    main()
    if args.large:
        for bits in (127, 521):
            large_mersenne(bits)
