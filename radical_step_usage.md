# Computing a pointed radical step

Place `radical_step.py` alongside `radical_bench.py`. The self-test also uses `radical_verify.py`. The FLINT backend was tested with Python 3.12 and python-flint 0.9.0.

```sh
python -m pip install python-flint==0.9.0
python radical_step.py 2907043 2494072 2881900 47
python radical_step.py --self-test
```

The four integers are `p,b,c,N`. They specify the curve `y²+(1-c)xy-by=x³-bx²` over the prime field and the point `P=(0,0)` of exact order `N`. The code accepts integers `N ≥ 4` and odd primes `p` coprime to `N`. It verifies smoothness and exact order. General-degree order validation factors `N`. Callers with validated inputs can pass `validate=False` to exclude validation from measurements.

The example computes a quotient with Weierstrass coefficients `[25144, 412971, 412971, 1527426, 1459983]` in the order `[a1,a2,a3,a4,a6]`. The distinguished point is `[339368, 509967]`. The change `(u,r,s,t)=(2390849,339368,2185025,509967)` sends the next Tate model to this quotient by `x=u²X+r, y=u³Y+s·u²X+t`. Continue from the returned Tate coefficients as follows.

```python
from radical_step import radical_step

p, N = 2907043, 47
first = radical_step(p, 2494072, 2881900, N)
second = radical_step(p, **first["next_tate"], n=N)
assert first["next_tate"] == {"b": 1394957, "c": 439833}
assert second["point"] == [299902, 2313145]
```

A branch is specified by the field element `alpha` satisfying `alpha**N == signed_radicand` in the field. The first step above returns `alpha=1725627` and `signed_radicand=1470554`. The program selects the unique root when `gcd(N,p-1)=1`. For other cases, supply `--alpha A`, pass `alpha=A` to the function, or pass a root-selection function `choose_root(signed_radicand,N,p)`. The caller chooses the branch, and the implementation checks its defining equation. If no root is available in the base field, this prime-field implementation cannot evaluate that branch. The theorem allows arithmetic over the radical extension.

The self-test compares two successive 47-isogenies against direct Vélu evaluations from an explicit order-47³ point and verifies all five transformed coefficients. It also checks 44 branch outputs, including even and composite degrees, against independent curve arithmetic. The largest additional degrees are 1009 and 1024. The order-47³ point is a test witness. Normal input consists only of the pointed Tate curve and branch selection.
