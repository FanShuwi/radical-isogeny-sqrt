# Smooth-degree evaluation of a selected radical isogeny by descent of a cyclic cocycle

Research note, 3 December 2026. This section constructs the factor-by-factor descent. The [three-jet algorithm](jet_descent.md) gives its fast implementation and operation counts.

## Statement

Let $`E=E_{b,c}`$ be a nonsingular Tate-normal-form curve, $`P=(0,0)`$ of exact order $`N\ge4`$, over a field of characteristic prime to $`2N`$. Write $`N=\prod_{i=1}^s d_i`$ with known factors $`d_i\ge2`$. Once the specified root $`\alpha=-\beta`$ is available, where $`\beta`$ has the convention in Decru 2026/2595, the full normalized quotient and that root's distinguished point can be computed by a tower of steps of degree $`d_i`$. Direct divisor arithmetic already gives the preliminary bound

```math
  (\log N)^{O(1)}\sum_i d_i^{O(1)} .
```

In particular a fixed smoothness bound gives a polynomial in $`\log N`$; the construction below more specifically gives $`O_B((\log N)^2)`$ for factors bounded by a fixed $`B`$. Arithmetic after root extraction is over $`K(\beta)`$. For the initial radicand one may use Decru's division-polynomial formula with a logarithmic addition chain. No intermediate choice of a root or torsion basis is needed.

## A rational cocycle that remembers the branch

Set $`D=[O]-[-P]`$, $`\tau(Q)=Q+P`$, $`a(Q)=\alpha x(Q+P)`$, and $`T f=a\,\tau^*f`$. Translation acts on divisors by $`\tau^*[V]=[V-P]`$. Then

```math
 \mathrm{div}(a)=D-\tau^*D,\qquad T^N=1 .
```

The latter follows because the full orbit product of the $`x`$-function is constant by its divisor. Evaluating at $`Q\to O`$ gives $`-b^2\prod_{i=2}^{N-2}x(iP)`$: the two factors from $`P,-P`$ have opposite linear terms of magnitude $`b`$, and the factor at $`O`$ has principal term $`t^{-2}`$. This is the inverse of $`\alpha^N`$.

Write $`H_N=\sum_{j=0}^{N-1}T^j1`$. To identify the branch *including its sign*, first work over the complex numbers in the notation of Decru's Lemmas 3.7, 3.9 and Proposition 3.11. Let $`z_0`$ represent $`P`$, $`\Lambda' = \Lambda+\mathbb Z z_0`$, $`K_\Lambda(z,w)=\sigma(z+w)/(\sigma(z)\sigma(w))`$, and $`\varepsilon=\beta\kappa_0^2/\sigma(z_0)^2`$. Tate normalization gives $`x(z)=\kappa_0^2(\wp(z)-\wp(z_0))`$. The sigma addition formula yields

```math
 \frac{K_\Lambda(z+z_0,z_0)}{K_\Lambda(z,z_0)}
   =\sigma(z_0)^2(\wp(z_0)-\wp(z+z_0)).
```

Consequently $`a(z)=\varepsilon K_\Lambda(z+z_0,z_0)/K_\Lambda(z,z_0)`$. The distribution relation gives

```math
 H_N(z)=e^{-cz}\frac{K_{\Lambda'}(z,w_0)}{K_\Lambda(z,z_0)},
```

where $`w_0`$ is the distinguished point for precisely this $`\beta`$, and $`c`$ is the constant in Proposition 3.11. The divisor is

```math
 \mathrm{div}(H_N) = D-\phi^*([O']-[-w_0]).
```

Thus the terminal point obtained by descending $`D`$ is the negative of the required output. This identification holds in characteristic prime to $`2N`$: on the finite étale selected-root cover of the smooth modular base used in Decru §3.4, the algebraic $`H_N`$ is defined in every fibre. Its poles at $`-jP`$, $`2\le j\le N-1`$, are genuine (only the term $`T^j1`$ has a pole there), so it has no whole zero fibre. Its divisor, interpreted as a section with permitted poles, descends fibrewise to a single degree-one zero divisor as below. Equivalently the resulting section and Decru's section agree on the dense characteristic-zero fibre of the flat modular base, and hence agree everywhere by separatedness. Local coordinates on elliptic curves, or the finite étale zero fibre below, give regular sections throughout; a vanishing computational chart never changes the point.

## One descent, including calibration of the next multiplier

Maintain an elliptic curve $`C`$, a translation point $`S`$ of order $`n`$, a nonzero point $`U`$, the divisor $`D_C=[O]-[U]`$, and a *scalar-calibrated* rational function $`a`$ with $`\mathrm{div}(a)=D_C-\tau^*D_C`$, $`(a\tau^*)^n=1`$. Initially $`(C,S,U,a)=(E,P,-P,\alpha x(\cdot+P))`$.

### Step 1. Form the subgroup trace

For $`d\mid n`$, put $`k=n/d`$, $`V=kS`$, $`J=\langle V\rangle`$, and construct the normalized Vélu quotient $`\pi:C\to C_1=C/J`$. Set $`T=a\tau^*`$, $`A_r=T^r1`$. Compute $`A_k`$ by binary powering of the exact rule $`A_{r+t}(Q)=A_r(Q)A_t(Q+rS)`$. Each intermediate has divisor $`D_C-(\tau^r)^*D_C`$, of pole degree at most two. Reduction to a function-field normal form after multiplication/translation therefore retains bounded size. Compute the remaining $`A_{kj}`$ along $`J`$ and form $`G=\sum_{j=0}^{d-1} A_{kj}`$.

### Step 2. Descend its divisor

We have $`T^kG=G`$. If $`U\notin J`$, then $`G(O)=1`$. At each $`-jV`$ with $`1\le j\lt d`$, the summand $`A_{kj}`$ has the unique simple pole there. The pole at $`U`$ has order at most one. It follows that

```math
 Z=\mathrm{div}(G)-D_C+\pi^*[O_1]
```

is effective of degree $`d`$, and is $`J`$-invariant by $`T^kG=G`$. Translation acts freely and $`\pi`$ is étale, so $`Z=\pi^*[U_1]`$ for a single rational point. The divisor-class relation gives $`\hat\pi(U_1)=U`$, thus $`U_1\ne O_1`$. Deduce

```math
 \mathrm{div}(G)=D_C-\pi^*D_1,\qquad D_1=[O_1]-[U_1].
```

### Step 3. Normalize the next multiplier

On the next curve put $`S_1=\pi(S)`$ and define the exact multiplier by

```math
 \pi^*a_1=a\,\frac{G\circ\tau}{G}.
```

The right side is $`J`$-invariant: $`T^k`$ fixes $`G`$ and commutes with $`T`$, so their ratio $`(TG)/G`$ is translation invariant under $`kS`$. Its divisor is the pullback of $`D_1-\tau_1^*D_1`$. Also $`(a_1\tau_1^*)^k=1`$ and $`T(G\pi^*f)=G\pi^*(a_1\tau_1^*f)`$. In particular the scalar in $`a_1`$ is retained. If another stage remains, solve this rational pullback identity for the scalar multiplying any representative of the known principal divisor of $`a_1`$. It can be computed by coefficient comparison in the function field; evaluating at a randomly chosen rational point is unnecessary.

### Step 4. Factor the full trace

The trace factors by cosets exactly, since

```math
 \sum_{j=0}^{n-1}T^j1=\sum_{i=0}^{k-1}T^iG
 =G\,\pi^*\left(\sum_{i=0}^{k-1}(a_1\tau_1^*)^i1\right).
```

The terminal $`U_{\rm out}`$ therefore corresponds to the divisor of the original $`H_N`$. Output $`-U_{\rm out}`$, together with the composed quotient. All quotient models can be normalized at each Vélu step. The textbook Vélu normalization (fixed first three Weierstrass coefficients and zero constant difference in the local coordinate expansion) is compatible with composition; alternatively track the elementary Weierstrass changes between the models. The distinguished point gives the next Tate parameters via Decru Lemma 2.2.

## Exceptional cases and actual arithmetic

At every later stage the composed dual takes $`U`$ to $`-P`$; its order is therefore divisible by $`N`$. After the first stage the residual kernel order is smaller than $`N`$, hence $`U\notin J`$. At the first proper stage it also holds since $`U=-P`$ has order $`N`$. If one uses a single stage $`d=N`$, there is the special overlap $`U=-P\in J`$. For the initial divisor the only term with a double pole at $`-P`$ is $`A_1`$, the only term with a pole at $`-jP`$ for $`2\le j\lt N`$ is $`A_j`$, and at $`O`$ the sum has value 1. These statements are obtained directly from $`\mathrm{div}(A_j)=[O]+[-(j+1)P]-[-P]-[-jP]`$, including the tangency for $`j=1`$ and the double zero at $`j=N-1`$. This again gives an effective degree-$`N`$ invariant divisor $`Z`$. In the proper-stage case collisions such as $`U=2jV`$ cannot occur since $`U\notin J`$. Characteristics 3 and small factors 2 and 3 require no division by those integers except the valid $`1/d`$ used below. Work with a general Weierstrass equation throughout.

One explicit implementation model uses $`K(\beta)(C)=K(\beta)(x)[y]/(W)`$. Here $`W`$ is the Weierstrass equation, written with all terms on one side. Rational multiplication, translation by a known point, and cancellation use ordinary univariate arithmetic and gcds. If preferred, form a representative for $`D_C-\tau^*D_C`$ as the reciprocal Miller chord function for $`U,-S`$, whose divisor is $`[O]+[U-S]-[U]-[-S]`$; vertical lines and tangents have their usual definitions, or use rational linear algebra in a bounded-degree Riemann–Roch space. All constants are retained. Each binary power costs $`O(\log n)`$ field operations at bounded rational degree. $`G`$, the coordinates of the degree-$`d`$ isogeny, pullbacks and their common denominators all have degrees polynomial in $`d`$.

Compute the degree-$`d`$ effective divisor $`Z`$ with local orders or homogeneous divisor arithmetic, retaining the explicit additions and subtractions at $`O,U`$ and the points of $`J`$. For example, take the zero scheme of $`G`$ as a section of the line bundle $`\mathcal O(-D_C+\pi^*O_1)`$, instead of retaining the spurious zeros of its cleared affine denominator. Divisor arithmetic can alternatively use finite intersections and ideal quotients in affine projective charts and linear algebra; dimension is fixed and degrees are polynomial in $`d`$. No factorization or choice of a geometric zero is necessary. Its finite étale coordinate algebra $`B`$ has dimension $`d`$. The two coordinates of $`\pi`$ are regular on $`Z`$, because $`U_1\ne O_1`$. For either coordinate $`c`$ of $`\pi`$, $`\mathrm{Tr}_{B/K(\beta)}(c)/d`$ is its value at $`U_1`$. Thus coefficient-field operations of cost polynomial in $`d`$ recover both coordinates, even if $`Z`$ has no rational point. The case of a point at infinity in an intermediate computational chart is handled by its local coordinate or by switching the chart. Per stage the resulting bound is $`O(\log n)+d^{O(1)}`$ with the naive construction above, excluding one-time radicand and integer factorization. The more conservative statement at the top suffices.

## Scope and a separate obstruction

For a generic large prime $`N`$ the trace has no proper intermediate translation subgroup. This proof supplies no sub-square-root algorithm for that case. The existing $`\widetilde O(\sqrt N)`$ method remains preferable to dense degree-$`N`$ descent. For a segment $`H_m=\sum_{j=0}^{m-1}T^j1`$, $`2\le j\lt m\lt N`$ gives an exclusive simple pole at $`-jP`$; hence the degree of its explicit rational representative grows at least linearly in $`m`$. Moreover an identity $`(T-1)F=1`$ is impossible since applying the full trace gives $`0=H_N`$, contradicting its poles. Neither observation is an unrestricted arithmetic-circuit lower bound.

## References

- Thomas Decru, *Getting to the right root: radical isogenies of every degree*, IACR ePrint 2026/2595, especially §3.3, §3.4, Lemmas 3.7 and 3.9, Proposition 3.11. https://eprint.iacr.org/2026/2595
- Damien Robert, *Evaluating isogenies in polylogarithmic time*, ePrint 2022/1068. Its polylogarithmic evaluation from a precomputed representation and its ordinary smooth-kernel decomposition are separate from the root-to-point descent above. https://eprint.iacr.org/2022/1068
