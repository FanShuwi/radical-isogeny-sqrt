# Exact radical labels from a represented quotient

Research note, 12 December 2026 · [General algorithm](selected-root-isogenies.md) · [Small endomorphisms](small-endomorphisms.md) · [Checker](check_represented.py)

Work over an explicit $`k=\mathbb F_q`$, of characteristic $`p>3`$. Let $`P\in E(k)`$ have exact order $`N\ge4`$ prime to $`p`$. Write $`\phi:E\to E'`$ for the normalized quotient by $`\langle P\rangle`$. For the selected step we are given one valid radical root $`\alpha\in k`$ in the [input Tate coordinates](small-endomorphisms.md), with $`\alpha=-\beta`$ in Decru's notation. The output is the normalized Vélu codomain, the **signed** $`P'_\alpha`$, both next Tate parameters and the complete change of coordinates. Checking the radical uses a binary division-polynomial recurrence. Root extraction or choosing a root is separate. An expanded map of degree $`N`$ is excluded.

Put $`G=\gcd(N,q-1)`$. We distinguish three results.

1. **Label a given point.** Given an efficient signed representation of $`\phi`$ and $`B\in E'(k)`$ with $`\widehat\phi B=P`$, recover its absolute label $`\alpha_B`$ in expected polynomial time. This works for even and odd $`N`$. It needs neither the input radical nor logarithms. After a homogeneous level-four circuit is available, one fixed-degree division suffices. In odd degree it can be done in $`\langle P\rangle`$.
2. **Select a point given the map.** With the represented quotient and the selected root, no initial lift is needed. The additional costs beyond expected polynomial time are factoring $`G`$ and a polynomial number of multiplicative logarithms of prime orders $`\ell\mid G`$ in $`k`$. There is no full rational torsion assumption on either curve.
3. **Start from the curve.** On an ordinary curve, an explicit test succeeds exactly when the quotient by the **odd part** of the marked subgroup preserves the endomorphism order. On success the same bound covers finding the map. This includes prime degrees with $`G=N`$ and no rational division of $`P`$ by $`N`$. We give both unbounded families and an obstruction to the particular splitting method.

Polynomial costs include preprocessing and are in $`\log q`$ and the representation sizes, with evaluations on polynomial-degree extensions charged. We use [Robert's efficient representations](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf), including degrees and signed evaluation over extensions. A table on $`E(k)`$ alone is insufficient for this argument. In the first two results the cost of finding the input representation is separate.

For $`q=p`$ or $`p^2`$, the curve-input bound on success is an unconditional expected

```math
\exp\!\left(O\!\left(\sqrt{\log q\log\log q}\right)\right)
```

bit operations. In particular it is $`N^{o(1)}`$ for $`q=N^{O(1)}`$. The same applies with a supplied polynomial-size efficient representation. We make no general improvement for unstructured prime degrees.

## Removing the fourth power

Use $`D_T=[O]-[-T]`$ on either curve, and write $`\doteq`$ for equality up to a **single nonzero constant**. For $`\widehat\phi B=P`$, the function $`h=h_{\phi,B}`$ and its translation satisfy

```math
\mathrm{div}(h)=D_P-\phi^*D_B,\qquad
\alpha_B=\frac{h(Z)}{h(Z+P)\,x_{\rm Tate}(Z+P)} .
```

Existence is duality on $`\mathrm{Pic}^0`$. The [calibrated trace](selected-root-isogenies.md#the-cocycle-and-the-selected-branch) and the [sign calculation](small-endomorphisms.md#giving-the-fiber-its-exact-radical-labels) identify this constant for Decru's actual branch. In particular $`H_N\doteq h`$ for the root corresponding to $`B`$. All such $`B`$ have exact order $`N`$, since $`[N]B=\phi P=O`$.

Suppose first that we can evaluate $`J\doteq h^4`$. Merely taking translation ratios of $`J`$ can identify several different labels. Here is an alternative that also works if $`4\mid N`$. On short Weierstrass models set, for $`T\ne O`$,

```math
L_{2,T}(W)=\frac{2y(W)}{x(W)-x(W+T)},\qquad
L_{4,T}(W)=L_{2,T}(W)^2 L_{2,T}([2]W).
```

Take both functions to be 1 for $`T=O`$. The divisor of $`y`$ is $`[2]^*[O]-4[O]`$. The denominator has double poles at $`O,-T`$ and its four simple zeros are the solutions of $`[2]W=-T`$. Indeed at such an equality of abscissas the points are opposites and are outside the two-torsion. Thus

```math
\mathrm{div}(L_{m,T})=[m]^*D_T-mD_T,\qquad m=2,4.
```

Since multiplication commutes with $`\phi`$, the divisors now give

```math
F(W)=J(W)\frac{L_{4,P}(W)}{L_{4,B}(\phi W)}
       \doteq h([4]W).
```

Choose **any** $`D`$ with $`[4]D=P`$. Then at regular arguments

```math
\boxed{\displaystyle
\alpha_B=\frac{F(W)}{F(W+D)\,x_{\rm Tate}([4](W+D))}.}
```

The coordinate in the box is on the **input** Tate model. Both evaluations have the same unknown scalar, and the result is independent of $`D`$. This resolves the sign even when two labels have identical fourth powers.

For odd $`N`$ use $`D=[4^{-1}\bmod N]P`$. Otherwise a point in the finite étale fiber of size 16 can be found by constant-degree polynomial factoring over an extension of degree at most 16. There is no assumption that $`P`$ has a rational $`N`$-division point. The same identity yields ratios of $`h`$ at two generic arguments by taking fourth preimages of each, with bounded compositum degree. It works more generally for a rational mark $`B`$ with $`P`$ replaced by $`\widehat\phi B`$ in the divisor calculation. Only the boxed label formula requires the marked quotient situation.

## Obtaining one common scalar

We spell out the extension of the [homogeneous construction for odd primes](small-endomorphisms.md#supplied-maps-in-the-efficient-representation-model). Choose a squarefree product $`b>N`$ of successive primes greater than 16 omitting divisors of $`pN`$, stopping at the first crossing. To treat arbitrary rational target marks also omit divisors of $`\#E'(k)`$. Divisibility tests suffice. The omitted primes have total logarithm $`O(\log q)`$, so the prime number theorem bounds the largest prime by $`O(\log(3q))`$ and $`b=O(N\log(3q))`$.

Use Robert, Theorem 5.19 and Corollary 5.22, with the four-square matrix $`A`$ for $`b-N`$. The [padding and cost discussion](small-endomorphisms.md#the-projector-and-the-quotient) applies. On $`X=E^4\times (E')^4`$ use

```math
\Phi=\begin{pmatrix}
 A & -\widehat\phi\,1_4\\
 \phi\,1_4 & A^t
\end{pmatrix},\quad
A^tA=(b-N)1_4,\qquad \Phi\Phi^\dagger=\Phi^\dagger\Phi=[b],
```

where the dagger is the polarized dual. Use the product embeddings by $`|4[O]|`$ at the ends. Let $`\iota`$ insert a point into the first $`E`$ slot, and put $`B`$ in the first $`E'`$ slot of $`Y`$, with all other slots zero. Set

```math
V=[b^{-1}\bmod N]\Phi^\dagger Y,\qquad
v=[b^{-1}\bmod N]P .
```

Then $`\Phi V=Y`$ and $`v`$ is the first coordinate of $`V`$. For a general target mark use the inverse modulo $`\#E'(k)`$ and $`P=\widehat\phi B`$ here. Take product linear sections $`s_0,s_1`$ having divisor $`4[O]`$ on the first $`E`$ and first $`E'`$ factors respectively. On the remaining factors avoid the finitely many constant arguments in the following two restrictions. For a homogeneous lift of degree $`b`$ put

```math
Q(x)=\frac{s_1(\widetilde\Phi(\mathbf x))}{s_0(\mathbf x)^b},
\qquad
J(W)=f_{b,-v}(W)^4\frac{Q(\iota W+V)}{Q(\iota W)} .
```

Here $`\mathbf x`$ is any homogeneous representative. The quotient of the two $`Q`$ values has divisor $`4(bD_v-\phi^*D_B)`$, since all other varying target factors agree. The Miller function has divisor $`b[-v]-[-P]-(b-1)[O]`$. Thus $`J\doteq h^4`$ without a parity restriction. Miller evaluation is by a binary chain. The two offsets exclude $`O(b+N+\log b)`$ geometric points by pullback degrees, including the displayed duplication and chord charts. A bounded extension of sufficiently large constant degree gives bounded expected rejection time by Hasse's bound, since $`N\le(\sqrt q+1)^2`$.

**Why projective evaluation suffices in this model.** The multiplier-$`r`$ steps for $`r\mid b`$ use the level-four model of Robert, section 5.1 and Lemma 5.7. In fixed dimension $`g\le8`$ write $`\mathcal L`$ for the fourth power of a symmetric principal bundle at each step. Pullback of the next bundle is $`\mathcal L^r`$, since any discrepancy of the symmetric representatives is two-torsion. The [section generation argument](small-endomorphisms.md#supplied-maps-in-the-efficient-representation-model) using Mumford and Castelnuovo–Mumford applies for degrees $`r,2r\ge16`$. Thus a true step has a basepoint-free homogeneous tuple of degree $`r`$.

* On independent samples pushed through the prefix, require agreement with the projective images by linear cross-product equations. For the last step take the actual product images using the displayed matrix on the original samples. This fixes the terminal polarized identification. Use a solution nonzero on some sample.
* Certify that the degree-$`2r`$ monomials have evaluation rank $`D=(8r)^g`$, the full dimension by Riemann–Roch. Then all cross-products with a true tuple vanish identically. Dividing locally by its nonvanishing coordinates gives a global regular function, hence a constant. This prevents arbitrary scalar changes between evaluations.
* One can prune the monomial lists at every degree. Start with 1, multiply retained columns by each degree-one coordinate, and keep a basis on the samples. A discarded relation remains a relation on those samples after multiplication. Keep the actual monomials for the circuit. At degree $`j\ge1`$ at most $`(4j)^g`$ survive. On $`4D`$ samples, dense elimination through degree $`2r`$ costs $`O_g(r^{3g+1})`$ field operations in addition to point evaluations.
* If the prefix has multiplier $`a`$, a nonzero degree-$`2r`$ section pulls back to a nonzero section of degree $`8ra`$ on each elliptic factor. On a uniform product sample its probability of vanishing is at most $`8gra`$ divided by the smaller elliptic group size, by induction on factors. Choose the common sampling field to make this below $`1/2`$, possible in bounded degree since $`ra\le b`$. Until rank $`D`$ some nonzero section vanishes on the samples so far. Hence the expected sample count is at most $`2D`$. Restarting after $`4D`$ samples gives bounded expected trials. Compose the recovered tuples as a circuit.

The initial level structure costs bounded-degree torsion and odd steps transport it. **Conversion to the chain is charged.** Separate CRT torsion fields and the pairwise composita in the decomposition can have degrees polynomial in $`\log q`$ over $`k`$, since the primes are small and Frobenius on their torsion lies in $`\mathrm{GL}_2`$. The algorithm does not adjoin all the $`b`$-torsion at once. The bounded-degree claim concerns the common sample field, and the label evaluations once the circuit is available. It does not bound every field used to build the representation by a constant.

## Finding the rational fiber

A valid $`\alpha\in k`$ guarantees a rational lift by Decru's Galois-equivariant bijection. The geometric kernel of $`\widehat\phi`$ is Cartier dual to the constant cyclic kernel of $`\phi`$. Its rational subgroup is cyclic of order $`G`$. We construct a lift $`B_0`$ and a generator $`U`$ of that subgroup, using Robert, Propositions 6.4 and 6.6 for duals and division. Count points by Schoof.

Write $`N=AC`$ with $`A`$ the product of all **full** prime powers of $`N`$ supported on $`G`$. Repeated gcd removes them from $`C`$. For each coprime component $`m`$ denote the CRT projection of $`P`$ by $`P_m`$, so these projections sum to $`P`$.

**Part prime to $`q-1`$.** Let $`\pi`$ be the $`q`$-Frobenius. If $`C>1`$ form

```math
J_C=\frac{\phi(1-\widehat\pi)}{[C]}.
```

This is an integral map. Indeed, if $`\rho`$ is the quotient by $`\langle P_C\rangle`$, then $`1-\pi=f\rho`$ and $`\phi=\sigma\rho`$, giving $`J_C=\sigma\widehat f`$. The division algorithm needs no prior computation of $`\rho`$. Since $`\widehat\phi J_C=[A](1-\widehat\pi)`$ and $`\widehat\pi`$ acts as $`[q]`$ on rational points, take

```math
B_C=[(A(1-q))^{-1}\bmod C]J_C(P_C).
```

Then $`\widehat\phi B_C=P_C`$. This costs polynomial time without factoring $`C`$. Omit empty components throughout.

**Prime-power logarithms on rational points.** For each prime $`\ell\mid G`$ use the reduced Tate pairing on either elliptic curve $`L`$,

```math
L(k)/\ell L(k)\ \times\ L(k)[\ell]\longrightarrow\mu_\ell(k).
```

It is nondegenerate by [Robert, Theorem 3.26 and Remark 3.27](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/geometric_tate_pairing.pdf), since $`\ell\mid q-1`$. For an order-$`\ell`$ point $`X`$, pair against a uniform rational point until the value on $`X`$ is nontrivial. This succeeds with probability $`1-1/\ell`$. A logarithm of the corresponding value on $`Y\in L(k)[\ell]`$ gives the only possible digit $`j`$ for $`Y=[j]X`$. **Verify the point equality**, thus detecting nonmembership too. Miller evaluation with a moved divisor suffices. The logarithmically many chord charts exclude only $`O(\log\ell)`$ offsets, and bounded small fields can use tables.

For $`X`$ of order $`\ell^a`$ and $`Y`$ killed by $`\ell^a`$, start with $`t=0`$. At digit $`i=0,\ldots,a-1`$ solve

```math
[\ell^{a-1-i}](Y-[t]X)=[j]\,[\ell^{a-1}]X,\qquad
t\gets t+j\ell^i .
```

Reject if the left side is not killed by $`\ell`$ or if it fails the comparison. This tests membership and recovers the scalar without adjoining $`\mu_{\ell^a}`$.

**Parts supported on $`G`$.** Factor $`G`$. For $`m=\ell^a\parallel A`$, put $`w=\min(a,v_\ell(q-1))`$. On $`E'[m]`$ the dual maps onto $`\langle P_m\rangle`$, since its image lies in $`\ker\phi`$ and has order $`m`$. The rational lift of $`P`$ splits the restriction on rational points, giving

```math
E'(k)[m]\simeq \mathbb Z/m\mathbb Z
 \ \oplus\ \mathbb Z/\ell^w\mathbb Z .
```

Here is one way to compute generators, even when $`w\lt a`$.

1. Sample two independent uniform points in the full rational Sylow subgroup by multiplying by the prime-to-$`\ell`$ cofactor. Determine their orders by powering. Order the pair $`X,Y`$ with orders $`\ell^u\ge\ell^v`$.
2. If the top order-$`\ell`$ points satisfy $`[\ell^{v-1}]Y=[j\ell^{u-1}]X`$, replace $`Y`$ by $`Y-[j\ell^{u-v}]X`$ and repeat. This preserves the generated subgroup and lowers $`v`$. Restart if one point becomes zero. Independent top points certify a direct sum, since a nontrivial intersection would contain order-$`\ell`$ points. Check the product of the orders against the known Sylow size and restart on failure. A random pair generates with probability $`(1-\ell^{-1})(1-\ell^{-2})`$ by reduction modulo $`\ell`$.
3. Truncate the two cyclic factors to exponent at most $`m`$ by powering their generators. Write the images under $`\widehat\phi`$ as $`[s]P_m,[t]P_m`$ using the digit procedure. After swapping if necessary, $`s`$ is a unit. On the truncated generators take $`B_m=[s^{-1}\bmod m]X`$ and $`U_m=Y-[t]B_m`$. These still generate, and $`U_m`$ generates the kernel since $`\widehat\phi B_m=P_m`$ has exact order $`m`$.

Sum all the lift components to obtain $`B_0`$ and all the kernel generators to obtain $`U`$. For $`G=1`$, $`B_0`$ is already the answer. Otherwise compute two absolute labels and put

```math
\zeta=\frac{\alpha_{B_0+U}}{\alpha_{B_0}},\qquad
\zeta^i=\frac{\alpha}{\alpha_{B_0}},\qquad P'_\alpha=B_0+[i]U.
```

Indeed the chord formula for $`D_{B+U}-D_B-D_U`$ shows that $`h_{\phi,B+U}/h_{\phi,B}`$ equals $`h_{\phi,U}`$ times a pullback, up to constant. Translation by $`P`$ cancels the pullback. Thus the change in label is independent of $`B`$ and the bijection gives **exact order $`G`$** for $`\zeta`$. Solve by CRT and prime-power digits. Use the [signed change and Tate parameters](small-endomorphisms.md#giving-the-fiber-its-exact-radical-labels) from Decru, Lemma 2.2.

**Cost.** There are polynomially many order-$`\ell`$ logarithms in expectation. For $`q=p,p^2`$ use the rigorous Pomerance and Lovorn bounds as recorded in the [Handbook of Applied Cryptography, section 3.12, p. 130](https://cacr.uwaterloo.ca/hac/about/chap3.pdf). Include integer factorization via [Lenstra–Pomerance](https://doi.org/10.1090/S0894-0347-1992-1137100-0), generator selection and field conversions as in the [quadratic-field discussion](small-endomorphisms.md#bit-cost-of-the-field-logarithms). Full-field logarithms reduce subgroup equations to linear congruences. No heuristic smoothness or matrix-rank estimate enters this bit bound. For arbitrary $`q`$ keep the factoring and field-logarithm costs explicit.

## Ordinary curves from the marked input

Assume $`E`$ ordinary. Write $`M`$ for the odd part of $`N`$ in this note, $`M=RC`$ with $`C`$ as above, and set $`t=q+1-\#E(k)`$. The primes of $`R`$ are exactly the odd primes of $`G`$. If $`M=1`$ use a chain of degree-two quotients. Otherwise form

```math
z=\prod_{\ell\mid R}\ell^{b_\ell},\quad
b_\ell=\max\{i:(2\pi-[t]) /[\ell^i]\in\mathrm{End}(E)\},
\qquad
\delta=\frac{2\pi-[t]}{[z]},\quad
d=\frac{4q-t^2}{z^2}.
```

Then $`\delta^2=[-d]`$ and $`\mathrm{tr}(\delta)=0`$. Test divisibility using Robert, Proposition 6.6 and Example 6.7, each time starting from the original Frobenius expression. The norm $`4q-t^2`$ bounds the search and Bézout gives division by the product. This uses no factorization of the rest of the discriminant. At each $`\ell\mid R`$ the endomorphism $`\delta`$ generates the local order over $`\mathbb Z_\ell`$. Indeed the trace map splits off the scalars since 2 is a unit. Its rank-one kernel is generated by the primitive trace-zero element $`\delta`$. Primitivity here is in the actual order, which can be nonmaximal.

**Criterion.** For each $`\ell^e\parallel R`$, find $`\lambda_\ell`$ by the digit test above, rejecting unless

```math
\begin{aligned}
\delta P_{\ell^e}&=[\lambda_\ell]P_{\ell^e},\\
\ell\nmid\lambda_\ell &\quad\text{or}\quad
v_\ell(d+\lambda_\ell^2)=e .
\end{aligned}
```

The second test is independent of the chosen lift when $`\ell\mid\lambda_\ell`$. There is no test on $`C`$. Acceptance is equivalent to each of the following.

* There exists $`\gamma\in\mathrm{End}(E)`$ killing $`P_M`$ with $`\deg\gamma=MH`$ and $`\gcd(H,pM)=1`$.
* Under the identification of rational endomorphism algebras by the marked odd quotient, $`E`$ and $`E/\langle P_M\rangle`$ have equal endomorphism orders.

The second condition is horizontality for the endpoints, without an assumption on intermediate curves.

**Proof and construction.** If such $`\gamma`$ exists, the $`\ell`$-primary kernel has size $`\ell^e`$ and equals the marked subgroup. Every ordinary endomorphism commutes with $`\gamma`$, hence preserves this subgroup. Write $`\gamma=x+y\delta`$ locally. Then $`x=-y\lambda_\ell+c\ell^e`$. Its norm is

```math
y^2(d+\lambda_\ell^2)-2cy\lambda_\ell\ell^e+c^2\ell^{2e}.
```

The first test gives $`d+\lambda_\ell^2\equiv0\bmod \ell^e`$. If the second test failed the norm would be divisible by $`\ell^{e+1}`$, a contradiction.

Conversely, on the $`C`$ part set $`\lambda_C=(2-t)z^{-1}\bmod C`$. It acts as $`\delta`$ there and is a unit since $`2-t\equiv1-q\bmod C`$. Combine with the accepted residues to get $`\lambda\bmod M`$. Thus $`M\mid d+\lambda^2`$. For $`m=\lambda+aM`$ put

```math
\gamma=\delta-[m],\qquad
H=\frac{d+m^2}{M}=\frac{d+\lambda^2}{M}+2\lambda a+Ma^2 .
```

Choose $`a`$ by CRT to make $`H\equiv1\bmod C`$ and $`H\equiv1\bmod\ell`$ at the other unit residues. At a nonunit residue the second test already forces $`H`$ to be a unit. Adding $`0,M,2M`$ to $`a`$ gives three choices to avoid the at most two roots modulo $`p`$. This yields the first condition with $`O(\log q)`$-bit integers.

Split $`\gamma=\chi\phi_M`$ with degrees $`H,M`$ by Robert, Proposition 6.11. The marked subgroup accounts for the whole first kernel. The endpoint orders agree locally away from $`M`$ via $`\phi_M`$ and at primes of $`M`$ via $`\chi`$, since conjugation by the composition acts trivially in the commutative algebra. Indeed an isogeny of degree prime to a place has a local inverse given by its dual divided by its degree.

For the converse from equal orders, $`\delta`$ descends through $`\phi_M`$, proving stability. Choose a basis of $`T_\ell E`$ whose first vector lifts $`P_{\ell^e}`$. In this basis and in the enlarged lattice of the quotient (divide the first basis vector by $`\ell^e`$), the two matrices are

```math
\begin{pmatrix}a&u\\ \ell^e c&-a\end{pmatrix},
\qquad
\begin{pmatrix}a&\ell^e u\\ c&-a\end{pmatrix},
\qquad a\equiv\lambda_\ell\pmod{\ell^e}.
```

If the second test failed, $`\ell\mid a`$ and $`\ell^{e+1}\mid a^2+d=-\ell^e cu`$. Primitivity forces $`u`$ to be a unit, since killing the full $`\ell`$-torsion permits division by $`[\ell]`$. Thus $`\ell\mid c`$. The second matrix now vanishes modulo $`\ell`$, so the descended endomorphism is divisible by $`[\ell]`$, contrary to equality of orders. This proves the equivalences.

**Finish the computation.** Normalize the signed factor by its pullback on invariant differentials. If this scalar is $`v`$ on short models, postcompose by $`(x,y)\mapsto(v^2x,v^3y)`$. The scalar is available by evaluation over dual numbers after conversion, or differentiation of the homogeneous circuit. This gives differential 1, which fixes the short quotient and sign even with extra automorphisms. Push the remaining two-power subgroup forward and take normalized degree-two steps. Apply the same short-to-long change at both ends, as in the [normalization argument](small-endomorphisms.md#the-projector-and-the-quotient). The resulting map has the required kernel and normalized target. Apply the rational fiber algorithm to this full representation. No factorization of $`C`$ or $`H`$ is needed for splitting.

## Prime degrees and unbounded examples

For $`N=\ell\ge5`$ prime with $`E[\ell]`$ rational, let $`A_1=(\pi-1)/[\ell]`$. There is a rational root for a marked line **if and only if** $`A_1`$ preserves that line. In fact, a rational lift together with the rational dual kernel is equivalent to all of $`E'[\ell]`$ being rational. This is equivalent to integrality of $`(\pi'-1)/[\ell]`$ on the quotient, exactly descent of $`A_1`$. Here $`\pi'`$ denotes its Frobenius. Descent of an endomorphism through the quotient is equivalent to preservation of the kernel.

In particular, if also $`v_\ell(4q-t^2)\in\{2,3\}`$, the ordinary algorithm succeeds for **every valid rational-root input** on this curve. Indeed $`b_\ell=1`$ since $`\pi-1`$ is divisible by $`[\ell]`$ and the norm bounds further division. The test uses $`\delta=2A_1-[(t-2)/\ell]`$, so stability follows. The norm $`d`$ is either a unit, forcing a unit eigenvalue, or has valuation one, giving the second test automatically.

Here are three existence constructions for every prime $`\ell\ge5`$. Use the least prime $`p`$ in each indicated reduced progression. [Linnik's theorem](https://arxiv.org/abs/0906.2749) gives $`p=\ell^{O(1)}`$. The representatives below are 1 or a composite square, so $`p`$ exceeds the modulus and the chosen traces are nonzero with $`t\lt\sqrt p`$. For each construction take $`q=p`$ and an ordinary curve with endomorphism order $`\mathbb Z[A]`$ as specified. This is possible by [Waterhouse, Theorems 4.1 and 4.2](https://www.numdam.org/item/ASENS_1969_4_2_4_521_0.pdf). Indeed for $`A=(\pi-a)/[\ell^j]`$ the trace $`(t-2a)/\ell^j`$ and norm $`(p-at+a^2)/\ell^{2j}`$ are integral in each case and the order contains $`\pi`$. These are existence arguments, with no bound claimed here for generating such curves.

**Split with no rational division.** Take

```math
p\equiv1\pmod{\ell^8},\qquad
t=2+\ell^2,\qquad A=(\pi-1)/[\ell],\qquad N=\ell .
```

The order discriminant $`(t^2-4p)/\ell^2`$ is 4 modulo $`\ell`$. Exactly two lines are stable and both pass. The full $`\ell`$-torsion is rational and $`v_\ell(\#E(k))=2`$, so no generator has a rational $`\ell`$-division point. Every non-integer endomorphism has norm at least one quarter the absolute discriminant, by writing it in the basis $`1,A`$. No small endomorphism is needed here.

**Nonmaximal order and two different outcomes.** Take

```math
p\equiv1\pmod{\ell^{16}},\qquad
t=2+\ell^7,\qquad A=(\pi-1)/[\ell^2],\qquad N=\ell^2 .
```

Here $`z=\ell^2`$ because $`\delta=2A-[\ell^5]`$ is primitive. We have $`v_\ell(d)=3`$, so the order is nonmaximal at $`\ell`$. On the rational $`E[N]`$ choose a basis $`e,\delta e`$ by first doing so modulo $`\ell`$, where $`\delta`$ is nonzero nilpotent. The stable cyclic subgroups of order $`N`$ are generated by

```math
P=\delta e+[\lambda]e,\qquad \lambda\in\ell\mathbb Z/\ell^2\mathbb Z.
```

Indeed in a primitive eigenvector the coefficient of $`\delta e`$ must be a unit, and then $`\lambda^2=-d\bmod N`$. Each subgroup is stable under $`A`$, so $`\pi=1+[N]A`$ descends in this form and $`E'[N]`$ is rational. All roots exist. For nonzero $`\lambda`$ the norm test passes with valuation two. Yet $`[N]T=P`$ implies $`\pi T-T=AP=[\lambda/2]P\ne O`$ (division by 2 modulo $`N`$). At $`\lambda=0`$ the norm test fails, **despite stability and all roots being rational**.

**Inert obstruction with valid roots.** Let $`a=1+\ell`$ and choose a nonsquare $`u\bmod\ell`$ between 1 and $`\ell-1`$. Take

```math
p\equiv a^2\pmod{\ell^{12}},\qquad
t=2a+u\ell^4,\qquad A=(\pi-[a])/[\ell^2],\qquad N=\ell .
```

Now $`(t^2-4p)/\ell^4\equiv4u\bmod\ell`$ is nonsquare. Thus $`z=\ell^2`$ and $`\delta`$ has no eigenline. But $`A_1=1+[\ell]A`$ preserves every line, so every marked generator has all its labels rational. Again the full $`\ell`$-torsion is rational and $`v_\ell(\#E(k))=2`$. No single ordinary endomorphism can isolate any such kernel by the coprime split above. This is an obstruction to that method only. If the quotient is supplied, the label and fiber algorithms still apply.

## Synthetic checks

Run with Python 3.10+ and assertions enabled.

```sh
python -m pip install python-flint==0.9.0
python -B check_represented.py
```

All working fields in the table are prime fields. The [checker](check_represented.py) uses $`y^2=x^3+ax+b`$. The first five rows come from enumerating all cyclic subgroups on four curves. The remaining rows each specify a kernel by one generator in the script. Each count includes every generator of the indicated kernels and every **rational** root.

| $`p`$ | $`(a,b)`$ | $`N`$ | $`G`$ | How the quotient enters | Kernels | Signed outputs |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 311 | (18,12) | 5 | 5 | split, two eigenlines | 2 | 40 |
| 331 | (136,201) | 5 | 5 | split, ramified | 1 | 20 |
| 577 | (135,450) | 9 | 9 | split, $`\lambda=\pm3`$ | 2 | 108 |
| 577 | (135,450) | 9 | 9 | supplied, $`\lambda=0`$ | 1 | 54 |
| 541 | (0,3) | 5 | 5 | supplied, inert | 6 | 120 |
| 211 | (1,2) | 4 | 2 | two-power chain | 1 | 4 |
| 181 | (1,7) | 7 | 1 | split, $`C=7`$ | 1 | 6 |
| 193 | (1,3) | 8 | 8 | two-power chain | 1 | 32 |
| 421 | (1,68) | 12 | 12 | split then two-power chain | 1 | 48 |
| 311 | (1,17) | 10 | 10 | supplied, excess valuation | 1 | 40 |
| 431 | (1,15) | 15 | 5 | split, $`C=3`$ | 1 | 40 |
| 491 | (1,43) | 25 | 5 | supplied, excess valuation | 1 | 100 |
| | | | | **Total** | | **612** |

The odd splitting path handles **262** outputs, pure two-power chains **36**, and the supplied-map tests **314**. For the latter the script explicitly prepares the quotient by direct Vélu. These are tests of the transfer even when the ordinary criterion fails.

* In the enumeration, the full rational $`N`$-torsion is the entire relevant Sylow subgroup. There is no rational division of a generator by $`N`$. At $`p=577`$ the trace is 11 and $`\delta=(2\pi-11)/[9]`$ has norm 27. The two nonzero eigenvalues give norm $`36=9\cdot4`$ after shifting. The zero eigenvalue cannot isolate degree 9. At $`p=541`$ the trace is 17 and $`\delta=(2\pi-17)/[25]`$ has norm 3, with $`-3`$ nonsquare modulo 5.
* The split tests interpolate the divided Frobenius using pairs $`([z]X,(2\pi-[t])X)`$, first canceling a factor 2 in the numerator when $`t`$ is even. This changes the generator by a unit at odd primes. The script checks the resulting identity on more points than the cross-product degree bound and checks primitivity on prime torsion. It recovers the kernel of $`\widehat\chi`$ by polynomial gcd and uses $`\widehat\chi\gamma=[H]\phi_M`$ with the signed differential for normalization. This is a small explicit substitute for high-dimensional division and splitting.
* For the label computation the test uses actual product surfaces. Steps have matrix $`\left(\begin{smallmatrix}a&-c\widehat\phi\\ c\phi&a\end{smallmatrix}\right)`$ of multiplier $`r=a^2+Nc^2`$. For $`N=5`$ use $`(a,c)=(1,1),(2,-1)`$ in that order, with multipliers 6 and 9 and composite parameters $`(7,1)`$. Otherwise use $`(1,1)`$. The intermediate varieties are explicit products, so no level transport algorithm is needed in these tests.
* The script reconstructs a full tensor section from point images. In a slice, the four output coordinates $`1,x_1^2,x_2^2,x_1^2x_2^2`$ have no common base point as sections. Require a common denominator and all three products to lie in $`L(4r[O])`$ using $`8r+1`$ regular samples. Cross-products then agree identically. One column aligns the row scalars, and $`4r`$ independent rows determine the tensor. Evaluating at infinity uses the leading coefficient. In the two-step case multiply the second section on the intermediate image by the first section to the ninth power.
* For each generator the checker computes two labels without using the input root, using three offsets per label and two different fourth preimages in the even cases. It also compares $`F(W)/H_N([4]W)`$ at four distinct arguments, evaluating the original trace term by term. It checks the normalized quotient against direct Vélu, the dual equation, the two signed coordinates, all four change coefficients and the next parameters against [Decru 2026/2595](https://opencryptology.org/2026/2595), equations (6)–(9). The largest ambient field in these fixtures is $`\mathbb F_{p^4}`$.

For odd primes dividing $`G`$ the checker independently divides the Frobenius expression again on the output curve. For the failed tests the largest dividing prime power changes from 9 to 27 at $`p=577`$, from 25 to 5 at $`p=541`$, and from 1 to 5 in the $`N=10,25`$ rows. The successful tests preserve the local indices.

For example, at $`p=211`$ take $`P=(208,82)`$ on $`y^2=x^3+x+2`$. Its input Tate parameters are $`(15,0)`$. The normalized short quotient has coefficients $`(123,91)`$. These two roots both have fourth power 1.

| $`\alpha`$ | Signed point on the short quotient | $`(u,r,s,t)`$ on the long quotient | $`(b',c')`$ |
| ---: | ---: | ---: | ---: |
| 1 | (169,54) | (117,24,58,6) | (41,0) |
| −1 | (152,115) | (208,2,209,23) | (95,0) |

Both tested fourth preimages here lie outside $`\mathbb F_{211^2}`$. The checker also compares the general function ratios against explicit divisor lists outside the marked fiber, at eight distinct arguments each for two dual-kernel marks over $`\mathbb F_{311}`$ and a nonzero mark killed by 25 over $`\mathbb F_{181}`$.

These are algebraic checks. The script uses point enumeration, tiny logarithm tables and dense rational functions. It does not implement the general dimension-eight algorithm or benchmark asymptotic field logarithms.

## Attribution and scope

The [prior-work comparison](PRIOR_ART.md) applies. The radical correspondence and direct formulas are due to Castryck–Decru–Vercauteren and Decru, including [2026/2661](https://opencryptology.org/2026/2661). Quotients and forward images are already available by [square-root Vélu](https://arxiv.org/abs/2003.10118). For the torsor and cubical interpretation see Robert's [geometric Tate pairing](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/geometric_tate_pairing.pdf) and [cubical arithmetic](https://opencryptology.org/2024/517), section 6.2.3.

High-dimensional conversion, splitting and division are established machinery. See Robert, sections 5–6, and [Herlédan Le Merdy–Wesolowski](https://opencryptology.org/2023/1448). [Page–Robert, section 6](https://www.normalesup.org/~robert/pro/publications/articles/group_action.pdf) already treat the horizontal quotient from a rational generator with supplied degree factorization. See also Robert, Examples 6.7, 6.13 and 6.14, and [Galbraith–Gilchrist–Robert](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/climbing_volcanoes.pdf), Theorems 3.1, 3.2 and Corollary 3.4 for the local module and ascending cases.

The proposed addition is the explicit passage from a represented map to **absolute** function ratios and the complete prescribed-root output, together with the local test and its use on ordinary inputs. These arguments have not received independent peer review. There is no priority claim for horizontal evaluation or new resolution of the general ordinary inert quotient problem.
