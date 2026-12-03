# Three local derivatives recover the selected point at every descent

This supplements the [divisor proof](smooth_theta.md). The two coordinates come from the invariant derivatives of one weighted trace on the current curve.

## Normalizations and readout lemma

Let $`\pi:C\to C_1`$ be a normalized separable Vélu isogeny on general Weierstrass models, with $`a_1,a_2,a_3`$ the same on both curves. Let $`A\in C`$, $`B\in C_1`$ be nonzero. Suppose $`G(O)=1`$ and its divisor is

```math
\mathrm{div}(G)=[O]-[-A]-\pi^*([O_1]-[-B]).
```

This is the divisor of the subgroup trace in [the divisor construction](smooth_theta.md) with $`A=-U`$, $`B=-U_1`$. Denote by $`\partial`$ the derivation dual to $`\omega=dx/(2y+a_1x+a_3)`$. It is globally regular and nowhere vanishing, satisfies $`\partial x=2y+a_1x+a_3`$, and commutes with normalized isogeny pullback. Set $`L=(\partial G)/G`$. Then

```math
\begin{aligned}
x_1(B)&=x(A)-(\partial L)(O),\\[2pt]
(\partial_1 x_1)(B)&=(\partial x)(A)-(\partial^2 L)(O).
\end{aligned}
```

Here $`\partial_1`$ is the corresponding derivation on the target, so $`(\partial_1 x_1)(B)=2y_1(B)+a_1x_1(B)+a_3`$. In particular this recovers the sign of $`B`$, including at exceptional abscissas, and uses only division by 2 in the ground field.

The [algebraic proof](algebraic_jet_proof.md) gives both identities directly in arbitrary characteristic prime to $`2N`$, including characteristic three. It first establishes an identity for the logarithmic derivative of a function in terms of its principal divisor, and then applies the normalized Vélu formula.

For explicit jet arithmetic take $`t=-x/y`$, a uniformizer at infinity; then $`\omega=(1+O(t))dt`$. Compute Laurent jets in this actual parameter, applying $`\partial=(\omega/dt)^{-1}d/dt`$. Ordinary differentiation three times with respect to $`t`$ without the differential factor would in general give wrong coordinates. Alternatively compute $`\partial`$ on rational expressions, using $`\partial y=3x^2+2a_2x+a_4-a_1y`$. Characteristic 3 presents no exception for this recipe.

## Calibration for the next step

Use the notation of [the divisor construction](smooth_theta.md). On $`C_1`$, $`U_1`$ has order at least the original $`N`$, while the residual generator $`S_1`$ has order strictly smaller. When a stage remains, neither $`U_1=S_1`$ nor $`U_1=-S_1`$ can occur. Let the Miller chord $`g_{U_1,-S_1}`$ be the line monic in $`y`$ through these points divided by the monic vertical at $`U_1-S_1`$. Its reciprocal has divisor $`D_1-\tau_1^*D_1`$ and equals $`-t_1+O(t_1^2)`$. Put

```math
 c_1=-(\partial a)(O)G(S),\qquad a_1^{\rm mult}=c_1/g_{U_1,-S_1}.
```

Here the new multiplier is not the Weierstrass coefficient called $`a_1`$. The old multiplier has a simple zero at $`O`$ initially and at all later stages with residual order at least two. At every proper stage $`S\ne O,U`$ and $`S\notin J`$; furthermore $`\pi(S)\ne U_1`$ by their orders. Consequently $`G(S)`$ is regular and nonzero. By $`\pi^*a_1^{\rm mult}=a(G\circ\tau)/G`$, $`t_1\circ\pi=t+O(t^2)`$, and $`G(O)=1`$, the formula for $`c_1`$ is exact. Thus the algorithm needs the 3-jet of $`G`$ at $`O`$ and, only if there is another stage, the single value $`G(S)`$. A last-stage $`S_1=O_1`$ does not require a multiplier.

## Square-root per factor

Suppose one factor is $`d`$, and $`R=(n/d)S`$. As before, compute $`w=A_{n/d}`$ from the current multiplier by binary cocycle powering at cost $`O(\log n)`$. Its pole degree is bounded by 2. Let $`B_j=(w\,\tau_R^*)^j1`$, so its divisor is

```math
 [O]+[U-jR]-[U]-[-jR].
```

Successive reduced functions $`B_j`$ take constant field work per index because this divisor has bounded degree even after exact multiplication and translation. Put $`m=\lceil\sqrt d\rceil`$, and build the rational function $`H_m=\sum_{j=0}^{m-1}B_j`$ by a balanced common-denominator sum tree in $`\widetilde O(m)`$ field operations. Its degree is $`O(m)`$. Over a full block with head $`h=tm`$, the block contribution to $`G`$ is

```math
 B_h(Q)H_m(Q+hR).
```

Generate the reduced weight functions $`B_h`$ and points $`hR`$ by giant steps of size $`m`$ in $`O(d/m)`$ field operations, using the already available $`B_m`$ and the exact composition rule. At most $`m-1`$ tail terms cost $`O(m)`$ with updates. Simultaneously evaluate $`H_m`$ and its jets at the translates of $`O`$ and, when needed, $`S`$. Use the fixed quadratic function-field form $`(A(x)+yB(x))/C(x)`$, subproduct/remainder trees and fixed multiplicity Hermite evaluation; repeated abscissas can be coalesced. Translation preserves invariant derivatives, so jets around a regular head use the same operators. At a head where an individual block summand has a pole, multiply Laurent expansions before summing at the requested point.

Only a constant jet overhead is needed: the true poles of $`H_m`$ lie at $`U`$ (order at most 1, or 2 if it coincides with a pole from another listed form) and the $`-jR`$ (at most 2); $`B_h`$ has pole order at most 2. In a reduced common-denominator representation (remove polynomial gcd of $`A,B,C`$) at each fibre of the two-sheeted x-map, the necessary denominator multiplicity is bounded by these pole orders, up to a bounded local ramification factor. This also follows by interpolating the two inverse local branches, with a simple ramification correction at 2-torsion. Thus regularized values and jets require only fixed-order local expansions at exceptional affine abscissas. At $`O`$ use reversed leading coefficients of the polynomials and the Weierstrass Laurent parameter. Use complete local curve coordinates at ramification or infinity, not a division by a vanishing affine derivative. Computing expansions at all heads remains $`\widetilde O(m+d/m)`$ with fast polynomial arithmetic. For the terminal point obtain $`x_1(B),y_1(B)`$ by the lemma; obtain the quotient and at most one additional image point by ordinary square-root Vélu for odd prime degree (degree 2 is bounded; split even factors when necessary).

For the supplied prime factorization, put $`n_i=N/\prod_{j\lt i}d_j`$. The resulting arithmetic bound is

```math
\widetilde O\!\left(\sum_{i=1}^s\sqrt{d_i}+\sum_{i=1}^s\log n_i\right).
```

Here the summation notation means the prime *factors with multiplicity*; e.g. for 12, take 2,2,3. The tilde hides logarithms in polynomial arithmetic. If all factors are bounded by a fixed constant, use ordinary constant-degree computations instead and obtain $`O_B(\log^2 N)`$ including per-layer cocycle powering. The initial radicand/root and input assumptions are as in [the divisor construction](smooth_theta.md). A one-stage prime application remains square-root in its prime.

This estimate uses standard fast arithmetic, confluent multipoint evaluation, and ordinary normalized square-root Vélu with a supplied rational kernel generator. The [prime-field prototype](radical_fast.py) includes the polynomial tree operations, with [bounded direct fallback at exceptional heads](algebraic_jet_proof.md#bound-on-the-number-of-fallback-blocks).

## Codomain and arbitrary point image in the prime-field prototype

The implementation in `sqrt_quotient.py` uses the odd representatives of the nonzero kernel modulo sign. Write $`s_j=\sum u^j`$ over their abscissas $`u`$, $`h=(d-1)/2`$, and let $`F(X)=4X^3+b_2X^2+2b_4X+b_6`$, $`T(X)=F'(X)/2`$. The ordinary normalized Vélu formulas give

```math
\begin{aligned}
t&=6s_2+b_2s_1+b_4h,\\[2pt]
w&=10s_3+2b_2s_2+3b_4s_1+b_6h,\\[2pt]
a'_4&=a_4-5t,\\[2pt]
a'_6&=a_6-b_2t-7w.
\end{aligned}
```

For an input abscissa $`X`$ outside the kernel set $`r_j=\sum_u(X-u)^{-j}`$. Its image abscissa and x-derivative are

```math
\begin{aligned}
X'={}&X+F(X)r_2-T(X)r_1\\[2pt]
&+2(hX-s_1),\\[2pt]
\frac{dX'}{dX}={}&1+3T(X)r_2-2F(X)r_3\\[2pt]
&-(12X+b_2)r_1+2h.
\end{aligned}
```

These follow by expanding $`T(u)/(X-u)+F(u)/(X-u)^2`$ around $`X`$. The signed y-coordinate follows from normalized pullback of the differential. The implementation obtains $`s_1,s_2,s_3`$ via the reversed kernel polynomial to order three at infinity; the normalized Taylor expansion through degree three at $`X`$ gives $`r_1,r_2,r_3`$ by Newton's identities. A zero constant at finite $`X`$ signals an input in the kernel. All expansions are Hasse expansions; characteristic three is allowed.

For abscissas $`u,v`$ of a baby and a giant point, complete the square to get $`Y^2=X^3+AX^2+BX+C`$. The quadratic factor for their two sums up to signs is $`DZ^2-2LZ+M`$, where

```math
\begin{aligned}
D&=(u-v)^2,\\[2pt]
L&=u^2v+uv^2+2Auv\\[2pt]
&\quad{}+B(u+v)+2C,\\[2pt]
M&=(uv-B)^2-4C(u+v+A).
\end{aligned}
```

This quadratic equals $`(u-v)^2 (Z-x(U+V))(Z-x(U-V))`$ by the chord law. Odd baby indices $`1,3,\dots,2b-1`$ around giant centers $`2b,6b,\dots,(4g-2)b`$ cover all odd indices through $`4bg-1`$, each once. Set $`b\asymp \sqrt d`$, $`g=\lfloor(d-1)/(4b)\rfloor`$; the remainder has $`O(b)`$ terms. Build the product over baby indices as a polynomial in $`v`$ with truncated series coefficients in the expansion variable, and evaluate at all giant abscissas by a product/remainder tree. The factor $`(u-v)^2`$ is constant in the expansion variable and cancels upon normalization. Odd representatives $`1,3,\ldots,d-2`$ meet each pair exactly once even when the degree is odd composite. This is an implementation of the usual square-root Vélu idea, not a new claim about ordinary quotient evaluation.
