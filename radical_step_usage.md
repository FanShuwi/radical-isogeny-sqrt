# Computing a pointed radical step

Place `radical_step.py` alongside `radical_bench.py`. The self-test also uses `radical_verify.py`. The FLINT backend was tested with Python 3.12 and python-flint 0.9.0.

```sh
python -m pip install python-flint==0.9.0
python radical_step.py 2907043 2494072 2881900 47
python radical_step.py --self-test
```

The four inputs are $`p,b,c,N`$, in that order. They specify the curve

```math
E_{b,c}:\quad y^2+(1-c)xy-by=x^3-bx^2.
```

Its marked point $`P=(0,0)`$ must have exact order $`N\ge4`$ over $`\mathbb F_p`$, with $`p`$ an odd prime not dividing $`N`$. The code verifies smoothness and exact order; order validation factors $`N`$. Callers with validated inputs can pass `validate=False` to exclude validation from measurements.

The example computes a quotient with Weierstrass coefficients `[25144, 412971, 412971, 1527426, 1459983]` in the order $`(a_1,a_2,a_3,a_4,a_6)`$. The distinguished point $`(r,t)=(339368,509967)`$ gives the translation, and the other two parameters are $`u=2390849`$ and $`s=2185025`$. The change from the next Tate model to this quotient is

```math
x=u^2 X+r,\qquad y=u^3 Y+s u^2 X+t.
```

Continue from the returned Tate coefficients as follows.

```python
from radical_step import radical_step

p, N = 2907043, 47
first = radical_step(p, 2494072, 2881900, N)
second = radical_step(p, **first["next_tate"], n=N)
assert first["next_tate"] == {"b": 1394957, "c": 439833}
assert second["point"] == [299902, 2313145]
```

A branch is specified by the field element `alpha` satisfying `alpha**N == signed_radicand` in the field. In the paper’s notation the program accepts $`\alpha=-\beta`$. The first step above returns `alpha=1725627` and `signed_radicand=1470554`. The program selects the unique root when $`\gcd(N,p-1)=1`$. For other cases, supply `--alpha A`, pass `alpha=A` to the function, or pass a root-selection function `choose_root(signed_radicand,N,p)`. The caller chooses the branch, and the implementation checks its defining equation. If no root is available in the base field, this prime-field implementation cannot evaluate that branch. The theorem allows arithmetic over the radical extension.

The self-test compares two successive 47-isogenies against direct Vélu evaluations from an explicit point of order $`47^3`$ and verifies all five transformed coefficients. It also checks 44 branch outputs, including even and composite degrees, against independent curve arithmetic. The largest additional degrees are 1009 and 1024. The point of order $`47^3`$ is a test witness. Normal input consists only of the pointed Tate curve and branch selection.
