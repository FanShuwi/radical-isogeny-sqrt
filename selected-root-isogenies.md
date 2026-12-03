# Evaluating a selected radical isogeny by calibrated subgroup traces

Research draft, 4 December 2026. [Literature and novelty assessment](PRIOR_ART.md) · [Reproduce the checks](REPRODUCE.md). The costs below include work depending on the curve, point and selected root. The finite-field result uses existing algorithms for efficiently represented isogenies. The accompanying programs check this application through independent small-degree maps.

Let

```math
E_{b,c}:\quad y^2+(1-c)xy-by=x^3-bx^2
```

be smooth over a field of characteristic zero or of positive characteristic not dividing $`2N`$. Let $`P=(0,0)`$ have exact order $`N\ge 4`$, and let $`\phi:E_{b,c}\to E'`$ be the normalized Vélu quotient by $`\langle P\rangle`$. The input includes a chosen root $`\alpha=-\beta`$ in Decru's convention. Write $`\psi_n`$ for the Weierstrass division polynomials, with $`\psi_2=2y+a_1x+a_3`$. Then

```math
\alpha^N=(-1)^{N+1}\frac{\psi_{N-2}(P)}{b\psi_{N-1}(P)}.
```

The right side is computable in $`O(\log N)`$ field operations. The output is the normalized Vélu codomain, the prescribed signed point $`P'_\alpha`$ with $`\widehat\phi(P'_\alpha)=P`$, and the coordinate change to Tate normal form at that point. An expanded degree-$`N`$ rational map is not part of this output specification.

Decru supplies the root-to-point correspondence and explicit formulas for arbitrary $`N`$. We use a scalar-calibrated trace to evaluate that output. Factorization of the degree introduces no further choices of roots. [1]

## Main results

**Theorem 1.** Given a decomposition $`N=\prod_{i=1}^s d_i`$ into known integers $`d_i\ge2`$, the complete selected-root output is computable in

```math
\widetilde O\!\left(\log^2N+\sum_{i=1}^s\sqrt{d_i}\right)
```

operations over the field containing the input and its root. Soft notation allows logarithmic factors in the total degree $`N`$. Root extraction is charged separately. Integer factorization is charged when used to choose the decomposition. One can always take a single block $`d_1=N`$, obtaining the square-root bound without factoring $`N`$. An even block can be refined into powers of 2 and its odd part by exact division, within the same bound. An unrestricted prime degree costs $`\widetilde O(\sqrt N)`$, a balanced semiprime with known factors costs $`\widetilde O(N^{1/4})`$, and fixed smoothness gives polynomial cost in $`\log N`$.

**Theorem 2.** Suppose the actual working field is explicitly represented as $`k=\mathbb F_q`$, of odd characteristic prime to $`N`$, and contains the selected root. Put

```math
G=\gcd(N,q-1),\qquad R=P^+(G).
```

Here $`P^+(G)`$ is the largest prime factor of $`G`$ when $`G\gt 1`$; set $`P^+(1)=1`$. The complete output is computable in expected

```math
(1+\sqrt R)(\log q)^{O(1)}
```

bit operations, including point counting, integer preprocessing and construction of the isogeny representations. The theorem uses Robert's polynomial-time representation, splitting, dual and finite-algebra algorithms. These can have large constants and polynomial exponents. The general high-dimensional splitting subroutine has not been implemented in the accompanying code. [2]

## The cocycle and the selected branch

Put $`D=[O]-[-P]`$ and let $`\tau`$ denote translation by $`P`$. Define the multiplier and the operator by

```math
a(Z)=\alpha x(Z+P),\qquad T(f)=a\,\tau^*f.
```

Then $`\mathrm{div}(a)=D-\tau^*D`$ and $`T^N=\mathrm{id}`$. For the latter, the divisor of $`\prod_{i=0}^{N-1}x(Z+iP)`$ is zero. Its Laurent value at $`O`$ is $`-b^2\prod_{i=2}^{N-2}x(iP)`$, whose inverse is $`\alpha^N`$.

Write $`A_j=T^j(1)`$. Its divisor is $`D-(\tau^j)^*D`$, of polar degree at most two. Store its exact scalar together with a reciprocal chord representative. The composition rule

```math
A_{i+j}(Z)=A_i(Z)A_j(Z+iP)
```

permits binary powering while retaining bounded degree.

Decru's Kronecker distribution relation, using the supplied $`\alpha=-\beta`$, identifies the full trace $`H_N=\sum_{j=0}^{N-1}A_j`$ by

```math
\mathrm{div}(H_N)=D-\phi^*D',
```

where $`D'=[O']-[-P'_\alpha]`$. Over the complex numbers, express $`a`$ as the ratio of two translated Kronecker functions and apply Proposition 3.11. The same identification extends over the finite étale selected-root cover of the smooth modular base in §3.4. The trace has value 1 at $`O`$ and fixed permitted pole orders, and the descended divisor defines an algebraic point. Agreement with the characteristic-zero section therefore specializes in characteristic prime to $`2N`$. This step fixes which point, including its sign, corresponds to the original radical. The equation $`\widehat\phi(P')=P`$ alone allows all the branches. [1]

## A calibrated subgroup descent

Maintain a curve $`C`$, a translation point $`S`$ of order $`n`$, a nonzero mark $`U`$, and a rational multiplier $`a`$. Write $`D_C=[O]-[U]`$ and let $`T=a\tau_S^*`$. The two identities to maintain are

```math
\begin{aligned}
\mathrm{div}(a) &= D_C-\tau_S^*D_C,\\[2pt]
T^n &= \mathrm{id}.
\end{aligned}
```

Here $`\tau_S`$ is translation by $`S`$. Initially $`S=P`$ and $`U=-P`$. For $`d\mid n`$, put $`k=n/d`$, $`V=[k]S`$, and let $`\pi:C\to C_1`$ be the normalized quotient by $`\langle V\rangle`$. Set

```math
Q_d=\sum_{j=0}^{d-1}T^{kj}(1).
```

It satisfies $`T^kQ_d=Q_d`$ and $`Q_d(O)=1`$. For a proper first step $`U`$ is outside this kernel. Later the mark has original order $`N`$, whereas the residual kernel has smaller order, so the same condition holds.

The divisor

```math
Z_d=\mathrm{div}(Q_d)-D_C+\pi^*[O_1]
```

is effective of degree $`d`$. Its effectivity follows from the simple poles of the summands, their value at $`O`$, and the permitted pole at $`U`$. The cocycle relation makes it kernel-invariant. Since the kernel acts freely, $`Z_d=\pi^*[U_1]`$ for one rational point $`U_1`$. Consequently

```math
\begin{aligned}
\mathrm{div}(Q_d)&=D_C-\pi^*D_1,\\[2pt]
\widehat\pi(U_1)&=U,
\end{aligned}
```

where $`D_1=[O_1]-[U_1]`$. If the initial step uses $`d=N`$, there is an overlap at $`U=-P`$. The summand $`A_1`$ has the unique double pole there, the other kernel poles occur in their own summands, and $`Q_d(O)=1`$. The same divisor argument applies with these multiplicities.

If another layer remains, define its exact multiplier $`a_{\mathrm{next}}`$ by

```math
\pi^*a_{\mathrm{next}}=a\frac{Q_d\circ\tau_S}{Q_d}.
```

The right side is kernel-invariant. Write $`T_1=a_{\mathrm{next}}\tau_{\pi(S)}^*`$. Then

```math
T(Q_d\,\pi^*f)=Q_d\,\pi^*(T_1(f)).
```

It follows that

```math
\sum_{j=0}^{n-1}T^j(1)
=Q_d\,\pi^*\!\left(\sum_{i=0}^{k-1}T_1^i(1)\right).
```

Thus a tower computes the original selected branch.

There is a direct scalar update. Normalize the reciprocal chord representative by its leading term $`-\kappa t`$ at $`O`$, with $`t=-x/y`$. Initially $`\kappa=b\alpha`$. On the next curve the leading scalar is

```math
\kappa_1=\kappa Q_d(S).
```

The normalized map preserves the linear term of the local parameter. At a proper stage $`Q_d(S)`$ is finite and nonzero, since a zero would force $`\pi(S)=U_1`$, whose exact order is larger. Hence the input root is retained by a field multiplication and one trace evaluation.

## Recovering the signed point

Let $`\delta`$ be the invariant derivation and write $`v=\delta x=2y+a_1x+a_3`$. On the target, write $`v_1=2y_1+a_1x_1+a_3`$. Let $`\pi`$ be a normalized Vélu quotient, retaining $`a_1,a_2,a_3`$ on its target, and let $`A,B`$ be nonzero points on the source and target, respectively. Write $`D_A=[O]-[-A]`$ and $`D_B=[O_1]-[-B]`$. If a rational function $`Q`$ satisfies

```math
\mathrm{div}(Q)=D_A-\pi^*D_B,\qquad Q(O)=1,
```

then, putting $`L=\delta Q/Q`$,

```math
\begin{aligned}
x_1(B)&=x(A)-(\delta L)(O),\\[2pt]
v_1(B)&=v(A)-(\delta^2L)(O).
\end{aligned}
```

Use $`A=-U,B=-U_1`$ in the descent. Three local invariant derivatives therefore recover the exact signed point.

For an algebraic proof, if $`\mathrm{div}(Q)=\sum n_V[V]`$, one has

```math
\delta(\delta Q/Q)(Z)=-\sum_V n_Vx(Z-V).
```

The principal parts agree. The remaining constant is checked for a vertical line and a chord, using the sum of its intersection abscissas. Chords generate principal divisors. Substituting the divisor above and the two normalized Vélu sums proves the readout at $`O`$, together with its invariant derivative. Indeed, the derivative at $`O`$ of $`x_1\circ\pi-x`$ is $`\sum_{V\in\ker\pi\setminus\{O\}}(\delta x)(V)=0`$: opposite points cancel, and each point of order two contributes zero. No division by 3 is needed. Local leading coefficients can be computed as Hasse coefficients, covering characteristic 3 as well.

At an intermediate quotient $`\psi`$ of degree $`A`$, write $`M`$ for the positive mark and $`N=AB`$. The two useful identities are

```math
\widehat\psi(M)=P,\qquad [A]M=\psi(P).
```

Because $`\ker\psi=\langle[B]P\rangle`$, these imply $`[N]M=O`$. Its dual image has order $`N`$, so $`M`$ has exact order $`N`$. This strengthens the looser annihilator $`AN`$ used in an earlier proof.

## The cost of a layer

For translation by $`V`$ of order $`d`$, write $`B_j=T^{kj}(1)`$ for its calibrated cocycle powers. Set $`m=\lfloor\sqrt d\rfloor`$ and form the baby sum $`W_m=\sum_{j=0}^{m-1}B_j`$. Each summand has polar degree at most two. A balanced denominator tree constructs

```math
W_m=\frac{F(x)+yG(x)}{C(x)}
```

with degrees $`O(m)`$ in soft $`O(m)`$ operations. At each tree node the degrees are at most a constant times its number of leaves, and the translations used in construction have bounded degree.

Let $`s=\lfloor d/m\rfloor`$ and $`Z_r=Z+[rm]V`$. With the tail on the second line, the complete sum is

```math
\begin{aligned}
Q_d(Z)&=\sum_{r=0}^{s-1}B_{rm}(Z)\,W_m(Z_r)\\[2pt]
&\quad+\sum_{j=sm}^{d-1}B_j(Z).
\end{aligned}
```

Polynomial multipoint evaluation gives a fixed-order jet at all $`O(d/m)`$ block centers in soft $`O(m+d/m)`$ operations. At $`O`$, noninitial $`B_{rm}`$ vanish, so two derivatives of the baby sum suffice for the third derivative of a block. A constant number of columns also supplies $`Q_d(S)`$.

The common baby denominator is supported at its baby abscissas and at $`x(U)`$. The head $`[rm]V`$ of any noninitial full block avoids the points $`\pm[j]V`$ for $`1\le j\lt m`$, since $`m\le rm\le d-m`$. At a proper stage, where $`Q_d(S)`$ is needed, the column shifted by $`S`$ lies in the disjoint coset $`S+\langle V\rangle`$. At most two centers per column meet $`x(U)`$. These exceptional blocks, the initial block and the tail can be evaluated directly in total $`O(m)`$ work. Reduced representatives and bounded-order Laurent expansions give the same bound in small odd characteristic, using Hasse coefficients instead of factorial division.

The normalized quotient coefficients and $`\pi(S)`$ can be obtained by the existing square-root organization of Vélu sums. Apply the baby-sum and multipoint method to unweighted $`x,y`$, then recover the quotient coefficients from its equation at infinity while preserving $`a_1,a_2,a_3`$. The construction of ordinary square-root Vélu is established work. [3]

Preparing translation by $`[n/d]S`$ costs $`O(\log n)`$ bounded-degree cocycle operations. The readout and scalar update require fixed-order jets and a constant number of evaluations. Summing over the supplied blocks proves Theorem 1. The same construction may stop after a known partial factorization, without factoring the residual order. The abstract bound assumes fast polynomial arithmetic. The pure-Python prototype's packed integer multiplication has a different practical cost from optimal polynomial multiplication.

## A rational inverse for the remaining dual

**Lemma.** Let $`C`$ be an elliptic curve over $`k=\mathbb F_q`$ of odd characteristic $`p`$, let $`S\in C(k)`$ have exact order $`B\gt 1`$, and suppose $`\gcd(B,p(q-1))=1`$. Put $`K=\lvert C(k)\rvert`$ and $`t=q+1-K`$. The normalized quotient $`\phi_B:C\to D`$ and the unique inverse of $`\widehat\phi_B`$ on every rational point of $`C`$ can be computed in expected polynomial time in $`\log q`$, using the representation algorithms in [2].

**Proof.** Put $`h=K/B`$. Since $`2-t\equiv1-q\pmod B`$, choose

```math
k_0\equiv(1-h)(2-t)^{-1}\pmod B.
```

Set $`m_0=1+Bk_0`$. Sample $`z`$ uniformly modulo $`pK`$, and set $`m=m_0+B^2z`$, until

```math
\begin{gathered}
m\not\equiv 0\pmod p,\qquad m\not\equiv t\pmod p,\\[2pt]
\gcd(m-q,K)=1.
\end{gathered}
```

For primes dividing $`B`$, $`m-q\equiv1-q`$ is already a unit. For the other primes dividing $`K`$, its reduction is uniform and excludes one residue. The characteristic excludes at most two residues, leaving at least one third. Thus the probability is at least $`\varphi(K)/(3K)`$. If $`K`$ has $`w`$ distinct prime divisors, ordering them gives

```math
\begin{aligned}
\frac{\varphi(K)}{K}&\ge\prod_{i=1}^w\frac{i}{i+1}\\[2pt]
&=\frac1{w+1}\ge\frac1{1+\log_2K}.
\end{aligned}
```

The expected number of trials is at most $`3(1+\log_2K)`$, without factoring $`K`$.

Let $`u=(m-1)/B`$ and let $`\pi_q`$ be the Frobenius. The directly evaluable endomorphism $`\gamma=[m]-\pi_q`$ has degree

```math
\begin{aligned}
\deg\gamma &= m^2-tm+q=BH,\\[2pt]
H &= h+(2-t)u+Bu^2\\[2pt]
  &\equiv 1\pmod B.
\end{aligned}
```

The characteristic conditions make this degree prime to $`p`$, and $`\gcd(B,H)=1`$. The sizes of the integers have $`O(\log q)`$ bits. Coprime splitting and dual computation yield $`\gamma=\chi\circ\phi_B`$ with

```math
\deg\phi_B=B,\qquad\deg\chi=H.
```

The $`B`$-primary kernel has order $`B`$ and contains $`S`$, identifying the desired factor. Normalize the intermediate curve, adjusting both factors and the returned point consistently. Given $`M\in C(k)`$, take

```math
\begin{aligned}
e&\equiv(m-q)^{-1}\pmod K,\\[2pt]
R&=\widehat\chi([e]M).
\end{aligned}
```

Then

```math
\begin{aligned}
\widehat\phi_B(R)&=([m]-\widehat\pi_q)([e]M)\\[2pt]
&=M,
\end{aligned}
```

because $`\widehat\pi_q M=[q]M`$. The dual kernel is the Cartier dual of a constant cyclic group, hence isomorphic to $`\mu_B`$. Its rational kernel is trivial. This proves uniqueness. Schoof point counting and the cited representation algorithms supply the complexity. Neither $`H`$ nor $`K`$ is factored. ∎

For normalization in characteristic 3, complete the square on both curves. Write $`Y=y+(a_1x+a_3)/2`$ on the source and use $`X_0,Y_0`$ for the corresponding target coordinates. For the separable factor $`f_1`$ and a local parameter $`t_{\mathrm{loc}}`$ at the source origin, the pullbacks have expansions

```math
\begin{aligned}
f_1^*X_0&=cx+d+O(1/x),\\[2pt]
f_1^*Y_0&=\lambda Y+O(t_{\mathrm{loc}}^{-1}),
\end{aligned}
```

with $`\lambda^2=c^3`$ and $`c\lambda\ne0`$. Use the target coordinates

```math
X=(X_0-d)/c,\qquad Y'=Y_0/\lambda.
```

This restores the normalized differential and removes the constant translation in the abscissa, even if the differential multiplier was already one. Then return to the original long Weierstrass convention. Fixed Laurent precision suffices to determine $`c,d,\lambda`$ by finite-algebra evaluation [2]. Precompose the companion factor by the inverse change to preserve the composition.

## Proof of the finite-field theorem

Let $`A`$ contain the full prime power of each prime in $`N`$ that divides $`q-1`$, and put $`B=N/A`$. Thus $`\gcd(A,B)=1`$ and $`\gcd(B,q-1)=1`$. Calibrated descent through the $`A`$-part gives a map $`\psi:E\to C`$ and points $`S,M`$ satisfying

```math
\begin{aligned}
S&=\psi(P)=[A]M,\\[2pt]
\widehat\psi(M)&=P.
\end{aligned}
```

The point $`S`$ has order $`B`$, and $`M`$ has order $`N`$. When $`B\gt 1`$, apply the lemma. Its unique rational inverse must agree with the remaining selected-root continuation. If $`A=1`$, take $`S=M=P`$. If $`B=1`$, the calibrated descent is already complete. The resulting order-$`N`$ point determines the Tate change with a constant amount of arithmetic.

Only $`G=\gcd(N,q-1)`$ needs to be factored. Its prime support gives $`A`$ by repeated exact division of $`N`$. Bounded prime-divisor searches at doubling cutoffs find this support in $`(1+\sqrt R)(\log N)^{O(1)}`$ bit operations. A composite residual has a prime divisor at most $`R`$. A prime residual is recognized once the cutoff reaches its square root, which is also at most $`R`$. The bounded-search result is Lemma 13 of Bostan–Gaudry–Schost. [4]

Each prime layer in $`A`$ costs at most $`\sqrt R`$ times factors polynomial in $`\log q`$. There are at most $`\log_2N`$ layers. The residual lemma costs polynomial time in $`\log q`$, and $`N\le(\sqrt q+1)^2`$, proving Theorem 2.

Every valid rational-root input also satisfies

```math
NG\mid\lvert E(k)\rvert,\qquad G\le\sqrt q+1.
```

The order-$`N`$ cyclic group generated by the selected point meets the rational dual kernel, of order $`G`$, trivially. Their product is a subgroup of the target, which has the same cardinality as the source. This implies a uniform $`q^{1/4}(\log q)^{O(1)}`$ bound. If $`G=1`$, the cost is polynomial in $`\log q`$. At trace zero, $`N\mid q+1`$ gives $`G\mid2`$, with the same consequence for every rational selected root.

For an extension-field root, $`q`$ is the cardinality of the actual working field. Its cost cannot be assessed using only the smaller field of definition of the initial curve. In Theorem 1, arithmetic is over the field containing the supplied root.

## An ordinary mixed-degree example

Take $`k=\mathbb F_{29}`$, $`b=8,c=13,N=6`$. The trace is $`-6`$, so the rational group has order 36. There are two rational roots in the $`\alpha`$ convention, 4 and 25. The split is $`A=2,B=3`$. The intermediate and final normalized long models have coefficients $`(17,21,21,23,0)`$ and $`(17,21,21,0,21)`$. The residual kernel generator is $`S=(24,5)`$.

| Root | Intermediate positive mark | Final selected point |
|---:|---|---|
| 4 | (14,23) | (17,14) |
| 25 | (18,0) | (28,23) |

The unshifted endomorphism $`1-\pi`$ has degree 36, whose complement for $`B=3`$ is $`36/3=12`$, still divisible by $`3`$. With $`m=16`$, the degree becomes $`381=3\cdot127`$. Also $`m-q=-13`$ is invertible modulo 36, with inverse 11. The unique residual inverse carries the two intermediate marks to their respective final points. The independent rational-map verifier checks the initial dual, the residual dual and both signed outputs.

## Evidence and implementation boundaries

The full evaluator passes 991 curve/root inputs against direct formulas, counting 1,263 factor orderings. The extension adapter passes 424 non-base-field roots. The earlier finite-field test checks 152 labels, including 88 mixed-degree labels and 60 with a noncoprime original cofactor.

This audit additionally reconstructs 24 exact dual rational maps from their identity with scalar multiplication and checks bijectivity on all 1,380 rational points. It compares 127 dual-cofactor values, verifies the 88 partial-dual identities, and checks exact intermediate order on all 152 labels. Twelve further checks over the actual working field $`\mathbb F_{25}`$ include targets outside $`\mathbb F_5`$ and characteristic-primary components. A degree-14 division-point extension is used only as an independent oracle.

The general high-dimensional split remains a literature subroutine of Theorem 2. These tests check the reduction and branch through independent maps, and do not measure that subroutine's runtime. The complete fast program's public entry point accepts prime fields of characteristic at least 5. Separate checks verify the characteristic-3 normalization translation on two instances. General odd-characteristic coverage of the theorems rests on their algebraic proofs.

## Relation to earlier work

Castryck–Decru–Vercauteren introduced the radical step and its dual preimage. Their §5.1 and Lemma 8 already identify the unique rational radical and the horizontal ideal in the case $`\gcd(N,q-1)=1`$. These are not new observations here. Decru supplies the all-degree root-to-point formulas and Kronecker distribution relation. His §6 discusses composite degrees with arithmetic proportional to their product. [1, 7, 8]

Square-root Vélu already computes a quotient and forward point images. The additional output here is the particular signed dual preimage selected by one supplied radical. The trace algorithm retains its scalar through a factor chain and evaluates the necessary jets within the stated per-factor cost. We did not find an earlier end-to-end algorithm with these inputs, outputs and bounds in the sources compared in [PRIOR_ART.md](PRIOR_ART.md). This is a literature assessment, not a certification of priority. [3]

The finite-field theorem is an explicit reduction using Robert's representation, splitting and dual algorithms. Example 6.14 of his survey already treats rational prime-order kernels with distinct Frobenius eigenvalues. Page–Robert §6 treats horizontal kernels with a supplied degree factorization. Our shifted-Frobenius calculation gives the residual composite quotient without factoring its degree, and an inverse of its dual on every rational point. Combining that inverse with partial calibrated descent gives the stated dependence on the largest prime dividing $`\gcd(N,q-1)`$. The polynomial-time horizontal-quotient machinery belongs to the cited work. [2, 6]

Robert's geometric Tate-pairing paper and cubical-arithmetic paper already identify radical labels with isogeny fibers and explain their compatibility. The correspondence itself and the general idea of using a scalar lift are not claimed here. The proposed contributions are the explicit evaluated construction, its branch calibration and complexity accounting. [5, 9]

The recent $`j=8000`$ formulas and telescoping obstructions are separate explorations. They are not used for a sub-square-root claim on unrestricted prime-degree selected-root inputs. The finite-field reduction does not settle the general repeated-Frobenius-eigenvalue or ascending-kernel case. The ascending-isogeny algorithms in [10] use different supplied data and retain a square-root quotient step.

The algorithm derivations, draft proofs and verification programs were developed with OpenAI's models. This is a research draft with reproducible checks, open to independent mathematical review. Numerical tests do not replace the proofs or implement the general high-dimensional subroutine.

## References

1. Thomas Decru, *Getting to the right root: radical isogenies of every degree*, ePrint 2026/2595. Theorem 3.1, Proposition 3.2, Proposition 3.11 and §3.4. https://opencryptology.org/2026/2595
2. Damien Robert, *On the efficient representation of isogenies*, ePrint 2024/1071. Corollary 5.22, Propositions 6.4 and 6.11, and Example 6.14. https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf
3. Daniel J. Bernstein, Luca De Feo, Antonin Leroux and Benjamin Smith, *Faster computation of isogenies of large prime degree*, ANTS XIV, 2020. https://arxiv.org/abs/2003.10118
4. Alin Bostan, Pierrick Gaudry and Éric Schost, *Linear recurrences with polynomial coefficients and application to integer factorization and Cartier–Manin operator*, SIAM Journal on Computing 36 (2007), Lemma 13. https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf
5. Damien Robert, *The geometric interpretation of the Tate pairing and its applications*, Theorem 5.5 and Remark 5.6. https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/geometric_tate_pairing.pdf
6. Aurel Page and Damien Robert, *Clapotis: Evaluating the isogeny class group action in polynomial time*. https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/group_action.pdf

7. Wouter Castryck, Thomas Decru and Frederik Vercauteren, *Radical isogenies*, ASIACRYPT 2020, ePrint 2020/1108. §5.1 and Lemma 8. https://opencryptology.org/2020/1108
8. Thomas Decru, *Radical isogenies on every model*, ePrint 2026/2661. https://opencryptology.org/2026/2661
9. Damien Robert, *Fast pairings via biextensions and cubical arithmetic*, ePrint 2024/517, Example 2.6 and §6.2.3. https://opencryptology.org/2024/517
10. Steven D. Galbraith, Valerie Gilchrist and Damien Robert, *Improved algorithms for ascending isogeny volcanoes, and applications*, Corollary 3.4 and §4. https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/climbing_volcanoes.pdf
