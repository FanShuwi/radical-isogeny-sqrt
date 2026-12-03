# Reproduce the selected-root and finite-field checks

The [source archive](finite-field-checks.zip) is self-contained. It contains the selected verification entry points, their original source dependencies, the finite-field fixtures and the new independent rational-dual verifiers. Every payload file is recorded by SHA-256 in `MANIFEST.json`. The archive omits unrelated later explorations and temporary build products.

From the repository root, using Python 3.10 or later,

```sh
python -m venv .venv
.venv/bin/python -m pip install python-flint==0.9.0
python -m zipfile -e finite-field-checks.zip finite-field-checks
.venv/bin/python -B finite-field-checks/reproduce.py
```

On Windows, use the corresponding Python executable under `.venv/Scripts`.

The [recorded verification output](VERIFICATION.txt) comes from a fresh extraction of this archive. The driver fails on the first failed identity. It runs the following checks.

| Check | Expected coverage |
| --- | --- |
| Fast complete selected-root evaluator against direct output | 991 inputs and 1,263 factor orderings, plus large composite examples |
| Chosen roots outside the base field | 424 roots across 60 field/order pairs, including 300 branches with no base-field root |
| Mixed finite-field reduction via a division-fiber oracle | 152 labels, including 88 mixed-degree and 60 noncoprime original-cofactor cases |
| Absolute radical-label calibration | 22 signed labels and 126 division points |
| Bounded integer factor search | Both backends on integers 1 through 1,024; 756 degree splits and larger examples |
| Characteristic-3 normalization | Two exact rational-map translations and signed points |
| Independently reconstructed rational dual maps | 24 maps, all 1,380 rational points, 127 cofactor values and 88 partial-dual identities |
| Actual extension working field | 12 inverse checks over $`\mathbb F_{25}`$, including targets outside $`\mathbb F_5`$ and targets of characteristic-power order |

`r13_audit/dual_group_check.py` reconstructs the dual by solving the polynomial identity $`\widehat\phi\circ\phi=[B]`$, determines its ordinate from the differential multiplier, and checks every rational point on the small test curves. `r13_audit/extension_group_check.py` uses the actual $`q=25`$ Frobenius. A degree-14 division-point field is used only as an independent oracle in the latter test.

The preceding quotient and branch sources remain unchanged in the archive. Their exact rational maps and division fibers of degree $`B^2`$ are **verification methods**, not implementations of the polynomial-time high-dimensional subroutine in the finite-field theorem. Running these tests does not measure that theorem's asymptotic runtime. For the implemented general-field evaluator and its earlier native measurements, see [the existing program](factor_descent/README.md).

The [current proof](selected-root-isogenies.md) specifies the exact inputs and outputs, field assumptions, and the source of every complexity component. The [literature assessment](PRIOR_ART.md) distinguishes inherited algorithms from the proposed contributions.
