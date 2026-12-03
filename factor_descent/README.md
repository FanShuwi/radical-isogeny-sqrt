# A factored radical isogeny from one chosen root

Let $`P=(0,0)`$ have exact order $`N\ge 4`$ on a nonsingular curve in Tate normal form $`E_{b,c}`$ over $`K`$. Given the factorization of $`N`$ and the root $`\alpha=-\beta`$ in Decru's convention, the algorithm returns the codomain $`E'`$ of the normalized Vélu quotient $`\phi:E\to E'`$ together with the point $`P'`$ specified by that same root. It returns both coordinates of $`P'`$, the next Tate parameters $`(b',c')`$, and the coordinate change $`(u,r,s,t)`$. Different roots can give different points above $`P`$ under $`\hat\phi`$.

## Cost of a complete step

Write $`N=\prod_{i=1}^s\ell_i`$, with prime factors repeated according to multiplicity, and $`n_i=N/(\ell_1\cdots\ell_{i-1})`$. The research notes derive one extraction of a root of degree $`N`$ and

```math
O\!\left(\log N+\sum_i\log n_i\right)+\sum_i\widetilde O(\sqrt{\ell_i})
```

field operations, including the input-dependent radicand and quotient computations. Arithmetic after the root extraction takes place in $`K(\alpha)`$. The field has characteristic zero or characteristic coprime to $`2N`$. Integer factorization is supplied. Fast polynomial arithmetic underlies the soft-O estimate. The Python implementation uses packed integer polynomial multiplication over prime fields. The output has constant size; expanding a degree-$`N`$ rational map is a separate operation.

| Degree | Field operations in addition to the one root |
| --- | --- |
| $`N=\ell_1\ell_2`$ with primes of comparable size | $`\widetilde O(N^{1/4})`$ |
| Every prime factor is at most a fixed $`B`$ | $`O_B(\log N\,\log\log N)`$ using the balanced schedule |
| $`N`$ prime, with general input | $`\widetilde O(\sqrt N)`$ |

## How the root survives a quotient

Initially $`Tf(Q)=\alpha x(Q+P)f(Q+P)`$, so $`T^N=1`$. At a layer with translation $`\tau`$, multiplier $`a`$, residual order $`n`$ and next factor $`d`$, form the subgroup trace $`G=\sum_{j=0}^{d-1}T^{jn/d}1`$. The divisor of $`G`$ determines the next marked point. Three derivatives along the invariant differential recover the signed coordinates from the expansion at the origin. For the quotient $`\pi`$ at this layer, the next multiplier satisfies the exact identity

```math
\pi^*a_{\rm next}=a\,\frac{G\circ\tau}{G}.
```

The scalar in this identity carries the original root choice through the remaining factors. Baby steps, giant steps, and multipoint evaluation compute each layer's trace in $`\widetilde O(\sqrt d)`$ field operations.

Read the [branch and divisor argument](smooth_theta.md), [coordinate readout and per-factor cost](jet_descent.md), [algebraic proof of the derivative identity](algebraic_jet_proof.md), and [balanced schedule](balanced_strategy.md). An [independent Miller-function construction](smooth_kummer.md) supplies a second check at powers of two. The [prior-art comparison](PRIOR_ART.md) gives the published results used here and the scope of this research note.

## Reproduce

From this directory, run the following with Python 3.10 or later. The command line accepts prime fields $`p\ge5`$ with the chosen root in the base field. It takes the prime modulus and exact order of the point as input promises. Supplying the root makes its extraction cost independent of the timing.

```sh
python radical_fast.py --p 433 --b 283 --c 29 --alpha 93 --factors 2 2 3
python check_full_fast.py
python check_ordinary_branches.py
python check_extension_branches.py
python check_balanced_smooth.py --large
```

The first command gives $`P'=(405,301)`$, $`(b',c')=(163,397)`$, and $`(u,r,s,t)=(83,405,34,301)`$. The ordinary-curve fixtures at $`N=143`$ and $`1073`$ check every one of the $`N`$ roots in both factor orders against the direct equations and verify that the points are distinct. The quadratic-extension test checks 424 roots outside the base field with a separate bounded-factor adapter. At $`N=2^{520}`$ the balanced and Miller constructions agree on both base-field roots.

An optional check compares both implementations shipped in this repository. With `python-flint==0.9.0` installed, run `python check_against_original.py` from this directory. It checks the signed radicand, all five Weierstrass coefficients, both point coordinates, both Tate parameters, the coordinate change and the root. The five fixtures give 1,236 labelled inputs and 2,471 comparisons when the two factor orders differ.

## Timings

On the 512-bit prime-field fixtures, the following are median wall times from three alternating runs of the same Python implementation. Both columns recompute the radicand, check the supplied root, and produce the full pointed output. The single-block mode treats $`N`$ as one odd factor. These measurements isolate the effect of splitting in Python. The original C++/FLINT measurements are documented in the [repository README](../README.md).

| $`N`$ | One block | Factored |
| --- | ---: | ---: |
| $`3^{12}=531441`$ | 4.246 s | 0.0382 s |
| $`1013\cdot1019=1032247`$ | 8.602 s | 0.1187 s |

Run `python benchmark_factor_cutoff.py --repetitions 3` for all five fixtures. The [inputs](benchmark_512_fixtures.json) and [per-run timings](benchmark_512_results.jsonl) are included. The [Frobenius complement](complementary_degree.md) provides a separate check on a trace-zero family.

The derivation, implementation and checks in this follow-up were developed with OpenAI's models. This is a research note with reproducible tests. Its correctness and literature assessment remain open to independent review.
