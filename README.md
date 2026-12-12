# Square-root evaluation of a radical isogeny step

Given an elliptic curve $`E`$ and a point $`P`$ of exact order $`N\ge4`$, in characteristic zero or positive characteristic not dividing $`2N`$, the algorithm computes the quotient $`E'=E/\langle P\rangle`$ and the next kernel generator $`P'`$ selected by a particular root $`\alpha`$ of the degree-$`N`$ radical equation. The dual isogeny sends $`P'`$ back to $`P`$, so the output pair can be used for the next step. By evaluating Decru's five sums of prefix products in blocks, one step takes one root extraction and $`\widetilde O(\sqrt N)`$ additional field operations, including input-dependent preprocessing. The note gives the field assumptions and proof. The single-block Python implementation handles odd prime fields when the chosen root lies in the base field.

**中文摘要。** 给定椭圆曲线 $`E`$ 和恰好 $`N`$ 阶的点 $`P`$（$`N\ge4`$，域的特征为零或不整除 $`2N`$），选定一个 $`N`$ 次根，算法便可算出商曲线 $`E'`$ 和该分支对应的下一步核生成元 $`P'`$。输出的曲线与点可以直接用于下一步。算法对 Decru 公式中的五个前缀积之和分块求值，将一次开根以外的域运算降至 $`\widetilde O(\sqrt N)`$，其中已计入依赖输入的预处理。

[Initial square-root note (PDF)](radical-isogeny-sqrt.pdf) · [Run a worked example](radical_step_usage.md) · [Benchmark data](measurements/pointed_native_measurements.jsonl)

## Factored degrees and the chosen root

With the factorization $`N=\prod_i\ell_i`$ supplied, a follow-up research note derives a full step using one chosen root and $`\widetilde O(\sum_i\sqrt{\ell_i})`$ additional field operations. It recovers the same signed $`P'`$ as the original formulas. For two comparable prime factors the bound is $`\widetilde O(N^{1/4})`$. For fixed smoothness bound $`B`$, a balanced strategy gives $`O_B(\log N\,\log\log N)`$. General prime degree retains the square-root bound.

**复合次数更新。** 给定 $`N`$ 的素因子分解，每一层沿用同一个根指定的分支，最后得到规范商曲线和带符号的 $`P'`$。两个素因子大小相近时，域运算从平方根级降到四次根级。复杂度包括依赖输入的预处理，另计一次开根。

[Derivation, code and worked example](factor_descent/README.md) · [Prior work and scope](factor_descent/PRIOR_ART.md) · [Reproducible timings](factor_descent/benchmark_512_results.jsonl)

## Finite fields and the complete selected-root output

The [current research draft](selected-root-isogenies.md) consolidates the general-field proof and gives a finite-field reduction. If the selected root belongs to the explicitly represented working field $`k=\mathbb F_q`$, let $`P^+(m)`$ denote the largest prime factor of $`m\gt 1`$, with $`P^+(1)=1`$. Put

```math
G=\gcd(N,q-1),\qquad R=P^+(G).
```

Combining calibrated descent with Robert's efficient isogeny representations gives an expected $`(1+\sqrt R)(\log q)^{O(1)}`$ **bit-operation** bound for the same complete signed output. This includes point counting and integer preprocessing; the residual degree need not be factored. The proof also obtains $`NG\mid\lvert E(k)\rvert`$ and $`G\le\sqrt q+1`$, hence a uniform $`q^{1/4}(\log q)^{O(1)}`$ bound on valid rational-root inputs. When $`G=1`$ the bound is polynomial in $`\log q`$.

The polynomial-time horizontal-isogeny machinery is established work of Robert and Page–Robert. The [claim-by-claim comparison](PRIOR_ART.md) explains the overlap and the proposed additional branch-preserving reduction. The general high-dimensional splitting subroutine is cited, **not implemented or benchmarked here**. Its polynomial exponents can be large. The existing native timings above concern the square-root evaluator, not this finite-field theorem.

**有限域更新，2026-12-04。** 最新稿将完整带符号输出的理论成本进一步归约到 $`\gcd(N,q-1)`$ 的最大素因子。一般域上的指定根分层算法与有限域上的高维同源归约分别计费。文献对照明确标注前人的水平同源算法；复现程序独立核对分支、对偶和归约恒等式，尚未实现一般高维子程序。

[Current proof](selected-root-isogenies.md) · [Literature assessment](PRIOR_ART.md) · [Reproduction guide and source archive](REPRODUCE.md)

## A maximal supersingular family

[Theorem 6 at discriminant −20](cm20.md) treats every marked line for $`\ell>5`$ dividing $`p+1`$ on the specified maximal models over $`\mathbb F_{p^2}`$. Two maps found from the input and an absolute normalization recover the signed branch even at $`v_\ell(p+1)=1`$. The [synthetic checker](check_cm20.py) compares 1,656 outputs with the direct formulas.

**判别式 −20 特例。** 规范商、指定根对应的带符号点、下一步 Tate 参数和坐标变换均可求出，无需有理分点。这一特例的期望位复杂度在 $`p=\ell^{O(1)}`$ 时为 $`\ell^{o(1)}`$。

## Supersingular curves with a small endomorphism

For maximal or minimal curves over $`\mathbb F_{p^2}`$ with $`p>3`$, a [separate research note](small-endomorphisms.md) finds a pair of maps from the curve itself. If $`N\mid p\pm1`$ with the matching sign, $`p=N^{O(1)}`$ and a non-integer endomorphism of degree $`N^{o(1)}`$ exists, the full selected step takes expected $`N^{o(1)}`$ bit operations. The [synthetic checker](check_small_endomorphisms.py) compares 46,536 signed outputs with direct formulas. The asymptotic high-dimensional algorithms are theoretical.

**超奇异特例。** 对上述小自同态族，搜索映射的成本已计入。素数次数下，三维代数也能处理所有核，包括公共特征线。无需输入点在工作域内有有理分点。

## Represented quotients and ordinary curves

A [follow-up note](represented-quotients.md) recovers absolute labels in even and odd degree from a signed efficient quotient representation. It also constructs the map from an ordinary marked curve when the odd part of the quotient preserves the endomorphism order. For $`q=p,p^2`$, $`p>3`$ and $`q=N^{O(1)}`$, this gives expected $`N^{o(1)}`$ bit cost on that class with the root supplied. The [synthetic checks](check_represented.py) separate 298 curve-input outputs from 314 supplied-map outputs.

**指定根与普通曲线。** 已知可在扩域上带符号求值的高效商映射时，四分公式可恢复绝对根标签。对普通曲线，若指定核的奇数部分保持自同态环，算法还能从输入构造商映射。惰性素数次数的一般首次求商仍未解决。

## Research contributions

The initial prompt asked OpenAI’s GPT-6.2 Astra to explore a problem involving elliptic curve isogenies. Astra developed the algorithm, drafted the proof, and wrote the code and tests. The repository includes a checker that compares the results with termwise evaluation and direct Vélu computations.

**工作说明。** 最初给 GPT-6.2 Astra 的任务是探索一个与椭圆曲线同源有关的问题。Astra 给出了算法，起草了证明，并编写了代码和测试。仓库中的验证程序可将结果与逐项求和及直接使用 Vélu 公式得到的结果进行核对。

## Run a complete pointed step

The Python entry point outputs the normalized quotient coefficients, the distinguished point, the next Tate parameters and the coordinate change. It works over an odd prime field with a root in that field. See [the usage examples](radical_step_usage.md) for branch selection and iteration.

```sh
python -m pip install python-flint==0.9.0
python radical_step.py 2907043 2494072 2881900 47
python radical_step.py --self-test
```

## Verify the formulas

The independent checker uses the Python standard library. Its polynomial arithmetic uses schoolbook multiplication. It evaluates the five sums by both termwise summation and a balanced rational sum followed by a polynomial remainder tree. Direct Vélu sums provide a second construction of the output points.

```sh
python radical_verify.py
python radical_verify.py --degrees 509 1009 1024 --curves 1
python radical_verify.py --degrees 4 --curves 3
```

The first two runs span 55 supersingular pointed curves. The last run adds three more at the degree-4 boundary. Each invocation also executes the same two all-branch ordinary-curve fixtures. The ordinary cases are counted once in the note.

## Reproduce the native comparison in the note

Install the GMP/GMP C++ and FLINT development headers and libraries. The fast block implementation uses the FLINT 3.6.0 precomputed subproduct-tree interface. The recorded environment used GCC 14.2 and GMP 6.3. Run these commands from this directory.

```sh
g++ -O3 -std=c++17 -DCOMPARE_BLOCKED radical_projective.cpp -lflint -lgmpxx -lgmp -o radical_pointed_paired
taskset -c 3 ./radical_pointed_paired 5 < measurements/csidh512_fixtures.txt
taskset -c 3 ./radical_pointed_paired 5 < measurements/native512_fixtures.txt
```

On machines with a different CPU affinity mask, choose an available core. Fixture columns are $`N,p,b,c`$, in that order. The paired program implements Decru 2026/2661 Algorithms 1 and 2 on odd-order inputs and the blocked algorithm on the same inputs. Both compute one root and convert their projective or moment outputs to the same seven field elements $`(b',c',r,t,u,s,\alpha)`$. Their affine distinguished point is $`(r,t)`$. The driver checks the common output in each repetition, alternates the timed order, and prints each timing and the common output. The medians, individual times, inputs and outputs for all 14 fixtures are preserved in `measurements/pointed_native_measurements.jsonl`. Timings depend on machine and build.

## Additional scalar comparison

A separate native comparison isolates the radicand, last prefix and five raw moments. Its linear comparator uses a direct x-coordinate recurrence, half-kernel symmetry and batched inversions. These auxiliary results are preserved in the other two JSONL files.

```sh
g++ -O3 -std=c++17 radical_linear.cpp -lgmpxx -lgmp -o radical_linear
g++ -O3 -std=c++17 radical_block.cpp -lflint -lgmpxx -lgmp -o radical_block
python bench_native.py measurements/native512_fixtures.txt --repeat 5
./radical_linear 11 < measurements/csidh512_fixtures.txt
./radical_block 11 < measurements/csidh512_fixtures.txt
```

## Paper source

Compile `paper/radical_step.tex` with pdfLaTeX from the `paper` directory. The note uses the selected-root conventions of Decru 2026/2595.
