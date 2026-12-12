# Gluing at an inert prime and the cost of the first descending map

Research note, 12 December 2026 · [Starting obstruction](represented-quotients.md#prime-degrees-and-unbounded-examples) · [Synthetic checks](check_inert.py)

Can an auxiliary principally polarized quotient of a power of the input curve give the missing **signed** map? There is a dichotomy for maximal isotropic subgroups killed by the inert prime. The computable stable case stays on the original side of the conductor gap. **Every other case is equivalent, with polynomial overhead in fixed dimension, to obtaining one elliptic descent.** One such descent can be reused for every line on this curve at this prime.

The construction below still pays square-root cost for the first descent from the marked input. The obstruction applies to a specified set of operations. It gives no time lower bound for arbitrary algorithms.

## Setting and result

Let $`E/k`$ be ordinary over an explicit $`k=\mathbb F_q`$, of characteristic $`p>3`$. Let $`N=\ell\ge5`$ be prime, distinct from $`p`$, and **inert in the actual order**, so $`\mathcal O_\ell=\mathrm{End}(E)\otimes\mathbb Z_\ell`$ is the unramified quadratic maximal order. Inertness in the quadratic field alone at a prime dividing the conductor is insufficient. Write $`\pi`$ for Frobenius and $`t`$ for its trace. As in the [ordinary test](represented-quotients.md#ordinary-curves-from-the-marked-input), set

```math
b=\max\{j:(2\pi-[t])/[\ell^j]\in\mathrm{End}(E)\},\qquad
\delta=(2\pi-[t])/[\ell^b],\qquad \delta^2=[-d],\qquad
d=(4q-t^2)/\ell^{2b}.
```

Then $`\mathcal O_\ell=\mathbb Z_\ell[\delta]`$, $`-d`$ is nonsquare modulo $`\ell`$ and $`p\nmid d`$. Indeed the primitive trace-zero element generates the trace-zero summand and $`p\nmid t`$. Compute $`t`$ by Schoof and test each division from the original expression by [Robert, Proposition 6.6 and Example 6.7](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf). The norm bounds the number of tests by $`O(\log q)`$.

A rational point $`P`$ of order $`\ell`$ identifies $`E[\ell]`$ with $`F=\mathbb F_\ell[\delta]\simeq\mathbb F_{\ell^2}`$ via $`1\mapsto P`$. Frobenius acts by multiplication by a field element fixing the vector 1, hence all the torsion is rational. The promised valid radical in $`k`$ implies $`b\ge2`$. In fact $`(\pi-1)/[\ell]`$ must preserve the marked line by the [rationality criterion](represented-quotients.md#prime-degrees-and-unbounded-examples), so its residue must be scalar. Conversely $`b\ge2`$ then works for every line. We do not use the value of the root.

In fixed dimension $`g`$ use the product polarization on $`E^g`$. Let $`H\subset F^g`$ be Lagrangian, specified by a basis **in these coordinates**, and let $`Q_H:E^g\to B_H`$ be the associated polarized quotient of multiplier $`\ell`$. The multiplier of a map $`f`$ is $`m`$ if $`f^\dagger f=[m]`$, where the dagger denotes the polarized adjoint. We seek signed evaluation over extensions, up to polarized isomorphism of the target. In dimension one we require the normalized short Vélu model and map. For the higher-dimensional reduction the target is in the level-four theta model. Degrees and evaluation costs are part of the representation. An image curve alone does not supply this input.

**Theorem.** Put $`h(x,y)=\sum_i\bar x_i y_i`$, where conjugation sends $`\delta`$ to $`-\delta`$. Define

```math
r=\dim_{\mathbb F_\ell}(H+\delta H)-g.
```

1. The least possible $`v_\ell(\deg f)`$ among all isogenies $`f:E^g\to B_H`$, even without a polarization constraint, is exactly $`r`$.
2. When $`r=0`$, one can construct a representation of $`Q_H`$ from the stated input in expected polynomial time in $`\log q`$.
3. When $`r>0`$, constructing a representation of $`Q_H`$ and constructing the normalized signed quotient by $`\langle P\rangle`$ reduce to one another in expected polynomial time in $`\log q`$ and the representation costs. The reduction works for **any** prescribed $`\mathbb F_\ell`$-line in $`F`$ given by coordinates.

### The test that separates the two cases

In the basis $`P,\delta P`$ the coefficient of $`\delta`$ in $`h`$ gives the product Weil form, using $`e_\ell(P,\delta P)`$ as generator. Thus $`h|_H`$ is symmetric with values in $`\mathbb F_\ell`$. For $`x\in H`$, orthogonality to $`H`$ under $`h`$ is equivalent to $`\delta x\in H`$ by maximal isotropy. The radical is $`H\cap\delta H`$, the largest $`F`$-subspace in $`H`$. If its dimension over $`F`$ is $`a`$, then

```math
r=g-2a=\mathrm{rank}_{\mathbb F_\ell}(h|_H).
```

In particular a surface graph $`H=\{(x,\sigma x)\}`$ with $`\det\sigma=-1`$ has $`r=0`$ exactly when $`\sigma`$ commutes with $`\delta`$, i.e. is multiplication by an element of norm $`-1`$. All other graphs have $`r=2`$, including reflections with eigenspaces the desired line and a complement. The other Lagrangian planes are products of lines, also with $`r=2`$. Indeed a nonzero intersection with a coordinate plane forces the projection onto that coordinate to lie in the same line.

### A sharp obstruction on the target

For any variety isogenous to a power of $`E`$ use its Tate lattice $`L`$ inside the rational Tate space and define

```math
I(L)=\mathrm{length}_{\mathbb Z_\ell}(\mathcal O_\ell L/L).
```

The central action is independent of the identification by isogeny. Over the algebraic closure all homomorphisms between powers are matrices over the same commutative CM algebra after tensoring with $`\mathbb Q`$. For $`Q_H`$ identify the lattice of the target by inverse transport. It is the enlargement of $`L_0=T_\ell(E^g)`$ in $`\ell^{-1}L_0`$ corresponding to $`H`$. Saturation replaces $`H`$ by $`H+\delta H`$, so $`I(B_H)=r`$.

For any isogeny giving $`L\subset M`$ with quotient of length $`s=v_\ell(\deg f)`$, the quotient $`\mathcal O_\ell M/\mathcal O_\ell L`$ is generated by the images of two copies of $`M/L`$, using $`1,\delta`$. Hence

```math
I(M)-I(L)=\mathrm{length}(\mathcal O_\ell M/\mathcal O_\ell L)-s,\qquad
|I(M)-I(L)|\le s.
```

This proves the lower bound. It also limits constructions starting with $`I=0`$. Products add the indices. Subvarieties and connected quotients preserve zero since their lattices are intersections with central-action-stable rational subspaces and the corresponding projections. Duals preserve zero by the dual lattice and conjugation. Prime-to-$`\ell`$ isogenies preserve the index. Splitting a known map between zero-index objects into two isogenies of coprime degrees still gives index zero in the middle, since at least one leg is prime to $`\ell`$. These facts persist after base extension. Thus iterating these operations, even with matrix endomorphisms and product decompositions, cannot produce any positive-index target.

## Constructing both reductions

We use the following operation, justified below. Given a represented polarized map out of $`E^g`$ of multiplier $`\ell n`$ with $`\gcd(n,p\ell)=1`$, extract its first multiplier-$`\ell`$ factor, including the target and signed map. Its kernel is the part killed by $`\ell`$.

**Move to a block form.** A unitary transformation over $`F`$ sends $`H`$ to a direct sum $`H_0`$ of $`r`$ separate coordinate lines $`s_i\mathbb F_\ell`$ and $`a`$ planes $`F(1,z)`$ on disjoint pairs of coordinates, with $`z\bar z=-1`$.

* While the restricted form is nonzero, take a vector of nonzero norm, trying sums of pairs of basis vectors if needed. Send it to a coordinate vector of the same norm and clear that coordinate from the other generators over $`\mathbb F_\ell`$. A prescribed nonzero norm $`c`$ is easy to realize. Try uniform $`y`$ and solve $`x^2=c-dy^2`$, with success probability at least $`1/2`$ since the norm fiber has $`\ell+1`$ elements.
* The remainder is totally isotropic for $`h`$ and is an $`F`$-space by the radical calculation. For nonzero $`u`$ there, choose $`v`$ in the remaining ambient space with $`h(u,v)=1`$ and replace it by $`v-h(v,v)u/2`$. Now $`u/2+v,u/2-v`$ are orthogonal of norms $`1,-1`$. Send them successively to $`e_i,z e_{i+1}`$. This sends $`u`$ to $`e_i+z e_{i+1}`$. Subtract multiples of this vector over $`F`$ to clear both coordinates, using orthogonality. Continue on the complement.
* To send $`x`$ to $`y`$ of the same nonzero norm, set $`w=x-y`$, $`c=h(w,x)`$. If $`c\ne0`$, use $`R=1-ww^\dagger/c`$. Indeed $`c+\bar c=h(w,w)`$ gives $`R^\dagger R=1`$ and $`Rx=y`$. If $`c=0`$ and $`x\ne y`$, go via $`-y`$. Both denominators then equal twice the norm. These transformations fix all preceding orthogonal axes.

**Lift without a large search.** For each of the at most $`2g`$ transformations lift $`w`$ to $`W`$ over $`\mathbb Z[\delta]`$ with even coefficients. Put

```math
C=W^\dagger W/2+y\delta,\qquad
M=C\bar C,\qquad T_R=\bar C(C\,1-WW^\dagger).
```

Choose $`y`$ modulo $`\ell`$ to give $`C\equiv c`$. The real part already agrees by the trace identity. Three consecutive choices in this progression suffice for $`p\nmid M`$, since the leading coefficient of the quadratic modulo $`p`$ is a unit. Then $`T_R^\dagger T_R=[M^2]`$ and $`T_R\equiv M R\bmod\ell`$. The scalar modulo $`\ell`$ is in $`\mathbb F_\ell^\times`$. The product $`T`$ is a represented endomorphism with multiplier $`n`$ prime to $`p\ell`$, carrying $`H`$ to $`H_0`$ and with $`T^\dagger H_0=H`$. Its entries and multiplier have $`O_g(\log q)`$ bits in the basis $`1,\delta`$.

**Stable plane.** Lift $`z`$ to $`Z\in\mathbb Z[\delta]`$ and use

```math
D=\begin{pmatrix}1&\bar Z\\-Z&1\end{pmatrix},\qquad
D^\dagger D=[1+Z\bar Z]=[\ell m].
```

Vary a coefficient nonzero modulo $`\ell`$ by $`j\ell`$. Exactly one residue of $`j\bmod\ell`$ makes $`\ell\mid m`$ by the nonzero derivative, and at most two residues modulo $`p`$ make $`p\mid m`$. Try $`j=0,1,2,3`$. The kernel on $`E[\ell]^2`$ is the required plane. Extract its quotient by the stated operation.

**One line suffices for all lines.** Suppose $`S:E\to A`$ is a signed quotient by a known line $`K_0`$. Write the desired line as $`c K_0`$, taking the ratio of two generators in $`F^\times`$. Lift $`c`$ to $`C\in\mathbb Z[\delta]`$ with norm $`m`$ prime to $`p\ell`$ as above. The map

```math
G=S\bar C:E\longrightarrow A
```

has degree $`\ell m`$ and kills exactly $`cK_0`$ on $`E[\ell]`$, since $`\bar C C=[m]`$. Split off the first degree-$`\ell`$ factor. The endpoint $`A`$ here already has positive index.

**Assemble and reverse.** Take the product $`Q_0`$ of the block quotients. Extract the first multiplier-$`\ell`$ factor of $`Q_0 T`$ to obtain $`Q_H`$. Conversely, given $`Q_H`$, extract that factor of $`Q_H T^\dagger`$ to obtain $`Q_0`$. When $`r>0`$, decompose the polarized target and restrict to the first source axis. The only nonzero component is the desired elliptic factor, recognizable on small torsion prime to $`p\ell`$. Transfer this one line as above.

For an elliptic output use a short model, evaluate the pullback of the invariant differential, and postcompose by $`(x,y)\mapsto(v^2x,v^3y)`$ if the pullback scalar was $`v`$. This gives scalar 1. A short isomorphism with differential 1 is the identity in characteristic $`>3`$. Thus both the target and the map agree with normalized Vélu, including the sign, and descend to $`k`$. Conversion from a level-four elliptic model is fixed-degree geometry, for example by the spaces of functions with poles of order at most two and three at zero. For the differential one can convert the signed elliptic evaluator to Robert's HD representation and evaluate over dual numbers. See also the [normalization argument](represented-quotients.md#ordinary-curves-from-the-marked-input).

Finally, the lower bound on degrees is attained. In each stable block write $`D=\chi Q_{\rm block}`$ as above. Use $`\chi^\dagger:E^2\to B_{\rm block}`$ of degree $`m^2`$ instead of the block quotient. Keep each elliptic quotient. This gives a map to the target of $`Q_0`$ with degree valuation $`r`$. The factorization of $`Q_H T^\dagger`$ through $`Q_0`$ gives a final leg of multiplier $`n`$, a unit at $`\ell`$. This proves the theorem's equality as an existence statement.

## Cost of the auxiliary split

We detail the step with **different endpoints**. It uses Kani's diamond and Robert's padding argument ([Theorem 5.12 and Proposition 6.11](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf)). For a higher-dimensional endomorphism version see [Page–Robert–Soumier, Lemma 5.15](https://opencryptology.org/2026/276). Use the level-four model of [Corte-Real Santos–Piasecki–Wesolowski](https://opencryptology.org/2026/1142), in particular Proposition 4.3 for CRT quotients, Lemmas 6.7 and 6.23 for adjoints and product decomposition, and Theorem 6.25. Only fixed dimensions are used.

Suppose $`G:A=E^g\to B`$ has multiplier $`\ell n`$ as above, with a signed evaluator on extensions and the target model. Abstractly write $`G=u'u`$, where $`u:A\to U`$ has multiplier $`\ell`$ and $`u'`$ has multiplier $`n`$. The coprime parts of the kernel are maximal isotropic at their respective levels by the Weil pairing, which gives these polarized factors. We do not know $`U`$.

Take a squarefree product $`S>4\ell n`$ of successive primes above 16 avoiding $`p\ell n`$. Write $`S=a\ell+bn`$ with $`a,b>0`$. Start with $`1\le a\le n`$ in the required residue class, and allow adding $`0,n,2n`$ to avoid $`p\mid ab`$. Divide $`a,b,S`$ by $`\gcd(a,b)`$. The resulting $`m_1=a\ell,m_2=bn`$ are coprime because $`S`$ was prime to $`\ell n`$. Their sum is still squarefree and smooth.

On eight copies of $`A`$ use

```math
\rho=\begin{pmatrix}1_4&-D^t\\D&1_4\end{pmatrix},
\qquad D^tD=(a-1)1_4,\qquad \rho^t\rho=a1_8.
```

Take a quaternion four-square matrix for $`D`$ (zero if $`a=1`$). On eight copies of $`B`$ take $`\tau`$ of multiplier $`b`$ by two quaternion blocks. Four squares cost expected polynomial time unconditionally by Pollack–Treviño, *Finding the Four Squares in Lagrange’s Theorem* (2018), unconditional algorithm. The unit diagonal block in $`\rho`$ will avoid division by a padding integer.

Put $`G_*=\tau G^{\times8}\rho`$. The two orders of coprime splitting give

```math
G_*=u_2 u_1=v_1 v_2,\qquad
u_1=u^{\times8}\rho,\qquad u_2=\tau (u')^{\times8},
```

where the subscript gives the multiplier index. Only the first intermediate object is prescribed as $`U^8`$. With $`V`$ the second intermediate object, the map

```math
\Psi=\begin{pmatrix}u_1&u_2^\dagger\\-v_2&v_1^\dagger\end{pmatrix}
 :A^8\times B^8\longrightarrow U^8\times V
```

has multiplier $`S=m_1+m_2`$ and kernel $`\{([m_1]X,G_*X):X\in A^8[S]\}`$. Multiplication of the blocks and the kernel order verify both assertions. Compute this quotient, up to polarized isomorphism, using **only** evaluations of $`G_*`$ on separate small torsion bases.

Decompose the output into indecomposable polarized factors. Such a decomposition respects the indicated product up to permutations and isomorphisms. Indeed, for an indecomposable factor included in a second decomposition with components $`f_j`$, the integral positive semidefinite operators $`f_j^\dagger f_j`$ sum to 1. In the positive Rosati representation they are self-adjoint with spectrum in $`[0,1]`$. All conjugates of each eigenvalue are in this interval by the integral characteristic polynomial. The algebraic norm forces each nonzero eigenvalue to be 1. The resulting symmetric idempotents give orthogonal direct products, so only one component survives. Its image is a direct polarized factor there by the adjoint retraction.

For each output factor take the row $`J`$ of the computed quotient restricted to $`A^8`$. Then $`JJ^\dagger`$ is $`[m_1]`$ or $`[m_2]`$. Distinguish them by applying $`JJ^\dagger J`$ to a basis of $`A^8[s]`$ for a small prime $`s\nmid p m_1 m_2(m_1-m_2)`$. Each row is surjective on this torsion by the same identity. Among the first kind, $`J\rho^\dagger`$ is a component of $`[a]u^{\times8}`$ up to isomorphism. Keep precisely the rows nonzero on the first copy of $`A[s]`$. Now restrict the **original** rows $`J`$ to that copy. Since $`\rho_{11}=1`$, together they give $`u`$, with no residual scalar.

### Preprocessing and fields

* All multipliers in the applications have $`O_g(\log q)`$ bits. The largest auxiliary prime is $`O_g(\log q)`$ by the prime number theorem, since only $`O_g(\log q)`$ total log weight is omitted. The same reasoning applies to the row test. No factorization of $`n`$, of a padding coefficient or of the remaining discriminant is required.
* The maximum dimension in this split is $`16g`$. Level structure costs bounded extension degree for fixed dimension (use 8-torsion). At each auxiliary prime $`s`$, full $`E[s]`$ needs degree at most $`|\mathrm{GL}_2(\mathbb F_s)|<s^4`$. It can be obtained by small division polynomials. The CRT kernel uses these bases and their images under the known maps. Each primary subgroup and prefix kernel is defined over the common model field, so evaluation between steps needs only separate torsion fields and polynomial-degree composita as in Proposition 4.3. The algorithm never needs all the $`S`$-torsion in one field. Count the input models, the extension degrees and all evaluations. For the constructed maps there are a bounded number of successive splits for fixed $`g`$.
* From $`E,P`$ the available initialization is a single [square-root Vélu](https://arxiv.org/abs/2003.10118) quotient and signed forward evaluations on small CRT bases. Convert them by [Robert, Theorem 5.19 and Corollary 5.22](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf). This gives a compact first map in $`\widetilde O(\sqrt{\ell})(\log q)^{O(1)}`$ expected bit operations including conversion. The higher-dimensional reductions add only $`(\log q)^{O_g(1)}`$. These powers can be large.
* For $`M`$ requested lines on this same $`E,\ell`$ in the fixed basis, the total bound is $`(\widetilde O(\sqrt\ell)+M)(\log q)^{O(1)}`$, with polynomial-size signed representations. Always reuse the original first map. If new generators are supplied just as points, add two order-$`\ell`$ logarithms in $`\mu_\ell(k)`$ per point. Pair against $`\delta P`$ and $`P`$ in the appropriate order, with base $`e_\ell(P,\delta P)`$. This also prices coordinate conversion for explicit bases of $`H`$. A higher-dimensional map with an **unknown** kernel is outside the stated reduction.

## A direct signed extraction for reflection graphs

Choose distinct lines $`K,L`$ and let $`\sigma`$ act as $`+1`$ on $`K`$, $`-1`$ on $`L`$. Suppose the graph quotient $`Q:E^2\to B`$ is available in the complete $`|4\Theta_B|`$ embedding, with evaluation also on a length-15 jet at zero. This last capability is explicit here. An oracle only returning values on field points need not implement that interface. We can extract both normalized elliptic maps by constant-size linear algebra with one such jet per map and one call to $`Q`$ per evaluation.

**Why degree eight suffices.** The restriction $`Z\mapsto Q(Z,Z)`$ has kernel $`K`$ and factors through an embedding $`i:E/K\hookrightarrow B`$. Write $`X`$ for its image. The principal polarization restricts in degree 2 since the pullback to $`E`$ has degree $`2\ell`$. Thus $`i^*(4\Theta_B)\sim 8[O]`$, using symmetry to kill the possible two-torsion difference.

The restriction map on sections is surjective. Pull back $`4\Theta_B-X`$ by the étale isogeny

```math
(U,V)\longmapsto Q(U+V,U-V).
```

Its multiplier is $`2\ell`$. The inverse image of $`X`$ is $`E\times [2]^{-1}L`$, since $`2V`$ must belong to $`(1-\sigma)E[\ell]=L`$. The pulled-back bundle is an external product of degrees $`8\ell,4\ell`$. Its first cohomology vanishes by Künneth, hence so does the original first cohomology by trace, as the degree is prime to $`p`$. The restriction sequence gives surjectivity. The anti-diagonal interchanges the roles of $`K,L`$.

**Readout.** Use $`w=-x/y`$ on the short source at zero. Row-reduce the 16 projective coordinates modulo $`w^{15}`$, retaining the row operations. A common unit series is harmless. By Riemann–Roch on the embedded elliptic curve and étaleness, the pivot orders are $`0,1,\ldots,6,8`$. Take monic rows $`s_j`$ of orders $`j=5,6,8`$. The divisor of $`s_8`$ on that curve is $`8[O]`$.

* From $`s_6/s_8`$ subtract its Laurent constant to get $`X_1`$.
* From $`-s_5/s_8`$ subtract the multiple of $`X_1`$ canceling the $`w^{-2}`$ coefficient, then subtract the constant to get $`Y_1`$.

These are exactly the Vélu functions. They have only the allowed pole on the embedded curve and leading terms $`w^{-2},-w^{-3}`$ on the source. In the normalized Vélu sums every correction is regular with zero constant at zero. The differences therefore vanish using the spaces of functions with pole bounds two and three. In particular this fixes the sign. With $`U=w^2X_1,V=w^3Y_1`$ recover the target coefficients from

```math
V^2-U^3=A' w^4 U+B'w^6\pmod{w^7}.
```

Here $`U=1+O(w^4)`$ by evenness and normalization. The largest required index is $`8+6=14`$. The recovered linear forms and constants now work on every projective image, returning infinity at $`s_8=0`$.

### How the small surface examples are built

The [checker](check_inert.py) constructs the surface coordinates **before** calling elliptic Vélu for comparisons. On each copy of $`E`$ use $`1,x,\ldots,x^{2\ell}`$ and $`y,yx,\ldots,yx^{2\ell-2}`$ in $`L(4\ell[O])`$. For $`T\in E[\ell]`$ let $`F_T=f_{\ell,-T}`$ have divisor $`\ell[-T]-\ell[O]`$ and put

```math
c_T=F_T(Z)F_T(-Z-T),\qquad
(\rho_T s)(Z)=\frac{F_T(Z)^4}{c_T^2}s(Z+T).
```

Use the identity for $`T=O`$. The constant $`c_T`$ is independent of $`Z`$. The product of $`F_T(Z+jT)`$ over a full period is constant by its divisor and its square is $`c_T^\ell`$ by inversion. Thus $`\rho_T^\ell=1`$. Inversion conjugates $`\rho_T`$ to its inverse. On the graph, the two Weil commutators (fourth powers with a common sign convention) cancel by anti-isometry. The commuting tensor operators multiply according to the group law up to a scalar. That scalar has order dividing $`\ell`$ by powering, and dividing two by inversion, so it is 1.

This is the symmetric splitting of the translation action. Indeed any two such splittings differ by a character equal to its own inverse. Pullback from $`4\Theta_B`$ gives one since the fourth power removes the symmetric two-torsion ambiguity. The invariant sections therefore give the full level-four system on $`B`$. Summing over the graph projects onto them up to the invertible factor $`\ell^2`$. Select 16 independent traces by evaluation rank and use the same columns for the jets. For the latter compute $`u=w^2 x`$ from $`u=1-Aw^4/u-Bw^6/u^2`$ and expand the translated chord formulas, clearing $`w^{-4\ell}`$ on each factor.

This dense construction sums $`\ell^2`$ terms for each of $`(4\ell)^2`$ initial columns per sample. Even after choosing columns it still uses the full graph. It is an independent algebraic check of extraction and supplies no fast first quotient.

## Reproduction on the obstruction family

Run in the repository root with Python 3.10+ and assertions enabled.

```sh
python -m pip install python-flint==0.9.0
python -B check_inert.py
```

First take the [inert progression](represented-quotients.md#prime-degrees-and-unbounded-examples) with $`q=p`$, $`a=1+\ell`$, the least positive nonsquare $`u`$, the least prime $`p\equiv a^2\bmod\ell^{12}`$ and $`t=2a+u\ell^4`$. The test uses $`d=(4p-t^2)/\ell^4`$. It exhausts the Lagrangian planes in the torsion model, checking the rank formula, integral multiplier identities and the action of both lifts on subspaces. It also tests the stable block and every ordered transfer of lines in this model.

| $`\ell`$ | Stable graphs | Other graphs | Products of lines | Total |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 6 | 114 | 36 | 156 |
| 7 | 8 | 328 | 64 | 400 |
| 11 | 12 | 1308 | 144 | 1464 |

There are 36 further tests in dimensions 3 through 6, covering every possible rank in each dimension for these primes. The local checks use small norm tables. The row at 11 is purely a module test.

Next use actual curves $`y^2=x^3+Ax+B`$. The first row is the earlier small inert example. The last two use the exact progression.

| $`p`$ | $`\ell`$ | $`t`$ | $`(A,B)`$ | $`d`$ | Graphs | Restrictions | Signed comparisons |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 541 | 5 | 17 | (0,3) | 3 | 15 | 30 | 1380 |
| 1708984411 | 5 | 1262 | (892033110,675148212) | 10934952 | 15 | 30 | 1380 |
| 512127626501 | 7 | 7219 | (143583113667,110415830378) | 853168843 | 28 | 56 | 4368 |

* Point orders $`105,341796630,73161088469`$ respectively exceed $`4\sqrt p`$ and certify the claimed traces by Hasse's bound. Each $`-d`$ is a fundamental discriminant. The checker verifies the scalar action of Frobenius modulo $`\ell^2`$ and the action of $`\delta`$ modulo $`\ell`$ on two independent lifts. Thus $`(\pi-[a])/[\ell^2]`$ is integral in the progression rows and generates the full order by its discriminant. Full rational $`\ell`$-torsion is also checked on each elliptic quotient. All lines admit valid roots and $`v_\ell(p+1-t)=2`$ rules out rational division of a generator.
* **Verification expense.** For that independent Frobenius check the script constructs $`E[\ell^3]`$ over extension degrees $`25,25,49`$, respectively. In fact $`\pi=1+\ell U`$ on the Tate lattice with $`U`$ a unit modulo $`\ell`$. Binomial expansion gives $`\pi^j-1`$ equal to $`\ell^{1+v_\ell(j)}`$ times an invertible matrix. Thus a primitive $`\ell^3`$ point really needs degree $`\ell^2`$. Using this lift as preprocessing in the reduction would lose the desired bound. The reduction uses small CRT primes for division. The actual section traces and jet extraction in the table use the prime field.
* For each unordered pair of lines take one reflection and both restrictions. Check projective invariance under two graph generators. Multiply the entire jet by a common nonconstant unit. Compare with direct Vélu on $`4\ell+1`$ fresh points and all $`\ell^2`$ torsion points, using translation to avoid affine chart exceptions. A nonzero difference of two degree-$`\ell`$ maps to the same elliptic curve has degree at most $`4\ell`$ by the degree parallelogram law.
* In a separate test at $`p=541`$, initialize only one signed elliptic quotient by Vélu. Use $`c=1+j\delta`$ for $`-2\le j\le2`$ and $`c=\delta`$. For $`G=S\bar c`$, $`m=c\bar c`$, recover the multiplier-$`m`$ part of $`G^\dagger`$ by kernel gcd. Normalize the companion by the differential and interpolate $`\phi`$ from $`\widehat\chi G=[m]\phi`$ where $`G=\chi\phi`$. Compare with direct Vélu on all 525 rational points for each of the six lines, giving 3150 comparisons. This small substitute for splitting uses at most a quadratic extension.

These examples verify the algebraic reductions and the signed surface readout. The script uses dense interpolation and enumeration. The general dimension-$`16g`$ algorithm and its running time are outside these tests. The synthetic curves are fixtures, with no efficient curve-generation claim.

## Relation to earlier work

The [prior-work comparison](PRIOR_ART.md) and the [represented-map note](represented-quotients.md) apply. Graph gluing is classical Frey–Kani theory. Kani's diamond, high-dimensional representation, division, splitting and square-root Vélu are established tools. [Page–Robert, §§3.4, 6–7](https://www.normalesup.org/~robert/pro/publications/articles/group_action.pdf) already explain the conductor obstruction and the horizontal algorithm. [Galbraith, §§5 and 8, Problem B](https://opencryptology.org/2024/924) discusses obtaining an arbitrary descending isogeny and its evaluation. Here the additional statements concern the rank and exact minimum valuation for these inert gluings, the two reductions with prescribed kernels, and signed extraction from a reflection graph. There is no priority claim or general sub-square-root first-call result.
