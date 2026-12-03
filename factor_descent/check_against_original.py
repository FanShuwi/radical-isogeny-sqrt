"""Compare the factor descent with the original radical_step.py in this checkout.

Install python-flint==0.9.0 for the original implementation, then run
python factor_descent/check_against_original.py from the repository root.
"""
import sys
from math import prod
from pathlib import Path

from check_ordinary_branches import FIXTURES
from radical_fast import full_step, radicand

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from radical_step import radical_step


def cases():
    p, b, c, n = 433, 283, 29, 12
    rho = radicand(b, c, p, n)
    yield p, b, c, (2, 2, 3), [a for a in range(1, p) if pow(a, n, p) == rho]
    yield 2907043, 2494072, 2881900, (47,), [1725627]

    for p, b, c, left, right, base_root, zeta in FIXTURES:
        n = left * right
        powers = range(n) if n <= 1073 else (0, 1, left, right, n // 2, n - 2, n - 1)
        roots = [base_root * pow(zeta, k, p) % p for k in powers]
        assert len(set(roots)) == len(roots)
        yield p, b, c, (left, right), roots


def main():
    branches = comparisons = 0
    for p, b, c, factors, roots in cases():
        n = prod(factors)
        rho = radicand(b, c, p, n)
        orders = sorted({factors, factors[::-1]})
        for alpha in roots:
            original = radical_step(p, b, c, n, alpha=alpha)
            assert (original["p"], original["N"], original["signed_radicand"]) == (p, n, rho)
            expected = {
                "curve": tuple(original["quotient"]),
                "point": tuple(original["point"]),
                "tate": tuple(original["next_tate"][k] for k in ("b", "c")),
                "change": tuple(original["change"][k] for k in ("u", "r", "s", "t")),
                "alpha": original["alpha"],
            }
            for order in orders:
                assert full_step(b, c, p, order, alpha) == expected, (p, n, alpha, order)
                comparisons += 1
            branches += 1
        print(f"N={n}: {len(roots)} selected roots, {len(orders)} factor orders", flush=True)
    assert (branches, comparisons) == (1236, 2471)
    print(f"{branches} labelled inputs and {comparisons} complete comparisons passed.")


if __name__ == "__main__":
    main()
