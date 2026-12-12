# A selected radical on supersingular curves with a small endomorphism

Research note, 12 December 2026 · [Conventions and general bounds](selected-root-isogenies.md) · [Discriminant −20 case](cm20.md) · [Synthetic checks](check_small_endomorphisms.py)

Let $`p>3`$ be prime, $`k=\mathbb F_{p^2}`$ explicitly represented, and

```math
\pi_{p^2}=[-\epsilon p],\qquad \epsilon\in\{1,-1\}, \qquad N\ge4,\quad N\mid p+\epsilon .
```

We allow both maximal and minimal curves. For the specified degree $`N`$, the input is a smooth elliptic curve $`E/k`$, a point $`P`$ of exact order $`N`$, and the **particular** root $`\alpha=-\beta`$ of Decru's radical. In Tate coordinates $`P=(0,0)`$ and

```math
y^2+(1-c)xy-by=x^3-bx^2,\qquad
\alpha^N=(-1)^{N+1}\frac{\psi_{N-2}(P)}{b\psi_{N-1}(P)}.
```

We compute the normalized Vélu quotient $`\phi:E\to E'`$ in the sense of returning its codomain, the **signed** $`P'_\alpha`$ in $`\widehat\phi^{-1}(P)`$, the next Tate parameters and the change of coordinates. An expanded rational map is excluded. The root is supplied and can be checked by a logarithmic-length division-polynomial recurrence. We charge any extraction or choice of the input root separately. If the original model differs, convert at $`P`$ by Decru's Lemma 2.2 and transport the quotient back by the common change.

## Results and costs

Write $`\mathcal O=\mathrm{End}_{\bar k}(E)`$, use the reduced trace and the norm $`\deg`$, and set

```math
D=\min_{C\in\mathcal O\setminus\mathbb Z}
      \big(4\deg C-\mathrm{tr}(C)^2\big).
```

Subtracting an integer to center the trace at 0 or 1 shows that the least non-integer endomorphism degree is $`\lceil D/4\rceil`$. For a positive integer $`M`$ we follow Love–Boneh in calling the curve **$`M`$-small** if that minimum degree is at most $`M`$.

**Curve as input.** For $`4M\lt p`$ we can test $`M`$-smallness in expected $`(M\log p)^{O(1)}`$ bit operations. On success the same search gives two maps usable for **every** kernel. With $`L=\log(3p)`$ the complete selected step costs expected

```math
(M\log p)^{O(1)}\exp\!\left(O\!\left(
 \sqrt{L\log L}\right)\right)
```

bit operations. This includes finding the maps, constructing the quotient and calibrating its fiber. No factorization, endomorphism ring or class polynomial is supplied. We use unconditional expected-time algorithms, including any integer preprocessing for the field logarithms. If no search bound is supplied, start at one and double up to $`\lfloor(p-1)/4\rfloor`$. In particular the cost is $`N^{o(1)}`$ if $`p=N^{O(1)}`$ and $`M=N^{o(1)}`$. For prime $`N=\ell`$ this includes $`\ell^2\nmid p+\epsilon`$, when no $`X\in E(k)`$ satisfies $`[\ell]X=P`$.

**Maps as input.** For prime $`\ell\ge5`$, a nonzero additive commutator on $`E[\ell]`$ suffices for the direct construction. Invertibility of the commutator characterizes full matrix span and is stronger than needed. The reduction uses field logarithms in $`\mu_\ell(k)`$ and a way to evaluate a specified principal-function ratio. We give elementary formulas for the maps found here. A separate section also treats supplied endomorphisms in Robert's efficient representation model, including a way to handle a pair that commutes only after reduction. In this input model charge the cost of obtaining the maps separately. The same quadratic-field logarithm theorem applies in either input model.

The curve assumption is restrictive. The discriminant −20 case has a fixed pair and its own [offset calculation](cm20.md). For these inputs $`\gcd(N,p^2-1)=N`$. This gives a different bound on that subfamily of the general finite-field theorem. It gives no improvement for unstructured large prime degrees or for the first evaluation on ordinary inert curves.

## Finding a pair

The scalar Frobenius condition is equivalent to $`\#E(k)=(p+\epsilon)^2`$ and can be tested by point counting. In fact the characteristic polynomial then has a double root, and the endomorphism algebra has no nonzero nilpotents. Thus $`E(k)=E[p+\epsilon]`$. All geometric endomorphisms are defined over $`k`$, and the same holds for homomorphisms between curves with this same Frobenius scalar. The scalar persists on any $`k`$-isogenous quotient. In particular $`E'[N]`$ and $`\mu_N`$ are rational. Every point over $`P`$ under the dual is killed by $`N`$, by applying $`\phi`$, and has exact order $`N`$. All the root labels therefore lie in $`k`$ by Decru's bijection.

Let $`F:E\to E^{(p)}`$ be relative Frobenius. Search for cyclic separable maps $`W_i:E^{(p)}\to E`$ of degrees $`m_i\le M`$, including isomorphisms. For each pair compute

```math
J_i=W_i F,\qquad C_0=W_1\widehat W_2,\qquad
h=\mathrm{tr}(C_0),\qquad \Delta=4m_1m_2-h^2 .
```

**Pair lemma.** If $`D\le4M\lt p`$, the smallest positive $`\Delta`$ found is exactly $`D`$. One may restrict to $`3m_1m_2\le4M`$. A minimizing pair works simultaneously for all odd primes $`\ell\ne p`$.

*Proof.* Use the integral form $`(x,y)=\mathrm{tr}(x\bar y)`$, with $`\bar y=\widehat y`$. By the standard supersingular maximal-order theorem (see also [Love–Boneh, §4](https://arxiv.org/abs/1910.03180)) its Gram determinant on $`\mathcal O`$ is $`p^2`$. Choose a minimizer $`C`$ of discriminant $`-D`$, put $`I=2C-\mathrm{tr}(C)`$, and let

```math
U=\mathbb Z+\mathbb Z C,\qquad \Lambda=U^\perp\cap\mathcal O.
```

Here $`I^2=-D`$, $`\det U=D`$, and $`\Lambda`$ has rank two. Orthogonal projection injects $`\mathcal O/(U+\Lambda)`$ into $`U^*/U`$. Indeed the kernel of projection modulo $`U`$ consists of $`U+\Lambda`$. Thus the index is at most $`D`$. Taking determinants gives $`\det\Lambda\le p^2D`$.

Each $`J\in\Lambda`$ has trace zero and anticommutes with $`I`$, by polarization of the norm on trace-zero elements. Since $`dI`$ is invertible on the tangent line, differentiation gives $`dJ=0`$. Hence $`J=WF`$. In a Gauss-reduced basis $`J_1,J_2`$ of $`\Lambda`$ put $`m_i=\deg J_i/p`$, ordered increasingly. The $`W_i`$ have cyclic kernels once their degrees are seen to be less than $`p`$, since a noncyclic kernel would contain full prime torsion and yield a proper integer division of a basis vector in $`\Lambda`$. We have

```math
(J_i,J_i)=2pm_i,\qquad (J_1,J_2)=ph,\qquad |h|\le m_1,
\qquad 3m_1m_2\le 4m_1m_2-h^2=\det\Lambda/p^2\le D .
```

For $`m_1\ge2`$ this implies $`m_2\le2M/3`$. For $`m_1=1`$ we have $`4m_2\le4M+1`$, hence again $`m_2\le M`$. Conversely any positive $`\Delta`$ is the discriminant magnitude of the non-integer $`W_1\widehat W_2`$ and so is at least $`D`$. This proves equality, including the product bound.

For any searched pair, $`\mathrm{tr}(J_i)=0`$. Indeed an inseparable supersingular endomorphism and its dual are both inseparable, so its trace is divisible by $`p`$, and $`2\sqrt{pm_i}\lt p`$. Thus

```math
J_i^2=-pm_i,\qquad J_1J_2=-pC_0,\qquad
J_1J_2+J_2J_1=-ph,\qquad
\deg(J_1J_2-J_2J_1)=p^2\Delta .
```

If a minimizing pair became dependent on $`E[\ell]`$, after swapping indices some $`J_2-aJ_1`$ would kill $`E[\ell]`$. It would be divisible by $`[\ell]`$ in $`\mathcal O`$, by factorization through the quotient. As $`\ell\ne p`$, its quotient still has zero differential and factors through $`F`$. Replacing $`J_2`$ by that quotient divides the positive Gram determinant of the pair by $`\ell^2`$, giving a non-integer endomorphism of discriminant magnitude $`D/\ell^2`$, a contradiction. Independent traceless matrices in dimension two cannot commute in odd characteristic, since the centralizer of a nonscalar matrix is spanned by it and the identity. This proves the lemma. The minimizing pair may be chosen before seeing the marked point.

**Search cost.** For each $`m\le M`$ the $`m`$-torsion is available over an extension of degree at most $`m`$ by the scalar Frobenius. Enumerate it by division polynomials and finite-field factoring, enumerate cyclic kernels, apply small Vélu sums and test every post-isomorphism to $`E`$. Include the extra automorphisms at $`j=0,1728`$. Traces can be found from degrees of sums, or on small auxiliary torsion by CRT. All degrees, numbers of candidates and extension degrees are polynomial in $`M,\log p`$. Each auxiliary field can be handled separately. No knowledge of $`C`$ or $`\mathcal O`$ was used in the search. A pair with $`0<\Delta\le4M`$ also certifies success in the reverse direction by centering $`C_0`$.

For comparison, writing $`\psi_i=W_i^{(p)}`$ gives $`J_i=F_{E^{(p)}}\psi_i`$ and $`\widehat\psi_i=\epsilon\psi_i^{(p)}`$ by $`\widehat J_i=-J_i`$. For squarefree degrees these are Chenu–Smith structures. Their crossroads require distinct degrees with squarefree product. The pair lemma also allows equal degrees and nonsquarefree degrees.

## The projector and the quotient

For prime $`N=\ell`$, let $`A,B`$ be the matrices of the two endomorphisms in any basis of $`E[\ell]`$. The algebra they generate with 1 is

```math
\mathcal A=\langle 1,A,B,AB\rangle_{\mathbb F_\ell}.
```

This follows by Cayley–Hamilton and its polarization for $`AB+BA`$. Writing the four matrices as columns of length four, the square of their determinant is $`\det(AB-BA)^2`$ by expansion. In particular the pair lemma gives full span exactly when $`\ell\nmid D`$.

**Projector test.** Every line occurs as the kernel of a trace-one element of $`\mathcal A`$ if and only if $`AB-BA\ne0`$. Indeed a commutative algebra containing a rank-one projector preserves both its eigenlines, so at most those two lines occur. A noncommutative algebra has dimension at least three. In a basis with the requested line first, the space of elements with first column zero has dimension at least one. If all had trace zero it would be precisely the span of $`e_{12}`$. Then $`\mathrm{tr}(Y e_{12})=Y_{21}=0`$ for all $`Y\in\mathcal A`$ by closure under multiplication. Evaluation at the first basis vector would have rank at most one, making the space with first column zero at least two-dimensional, a contradiction. Scale to trace one. In the rank-three case the commutator is nonzero nilpotent. Its kernel is a common invariant line because the traceless parts of the two matrices anticommute with it. The proof includes this line.

Choose a complementary $`Q`$ by applying $`[(p+\epsilon)/\ell]`$ to uniform points and testing $`e_\ell(P,Q)\ne1`$. Two Weil pairings and logarithms to this base give the coordinates of any torsion point. Solve the linear equations for an element killing $`P`$ with trace one, and lift its coefficients to integers of size $`O(\ell)`$ in the four endomorphisms. For this lift $`X`$, choose $`\gamma=X+[a\ell]`$ with

```math
H=\deg\gamma/\ell=\deg X/\ell+a\mathrm{tr}X+a^2\ell,\qquad
\gcd(H,p\ell)=1 .
```

The determinant gives $`\ell\mid\deg X`$. At most one residue is forbidden modulo $`\ell`$ and at most two modulo $`p`$, so $`a=0,1,2,3`$ suffice. Put $`T=[(\mathrm{tr}\gamma)^{-1}\bmod\ell]P`$. Since $`\widehat\gamma=\mathrm{tr}\gamma-\gamma`$, we have $`\widehat\gamma T=P`$.

**Splitting and normalization.** More generally, suppose $`\gamma:E\to E_0`$ kills $`P`$, has degree $`NH`$ with $`\gcd(H,pN)=1`$, and $`\widehat\gamma T=P`$. Robert's coprime splitting gives

```math
\gamma=\chi\phi,\qquad \deg\phi=N,\quad \ker\phi=\langle P\rangle,\quad\deg\chi=H .
```

The subgroup $`\langle P\rangle`$ accounts for the entire part of the kernel supported on primes dividing $`N`$. This step constructs the intermediate curve without a factorization of $`H`$. We use [Robert, §§5–6](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf), especially Theorem 5.19, Corollary 5.22, Lemma 6.2 and Propositions 6.4, 6.11. Sums have a norm bound by the triangle inequality for $`\sqrt{\deg}`$ and exact degrees by small CRT pairings. One can take auxiliary products of distinct small odd primes avoiding the characteristic and the degrees, using separate polynomial-degree torsion extensions.

For clarity on padding, choose such a squarefree product $`B>NH`$ coprime to $`pNH`$ and solve $`B=uN+vH`$ in positive integers by taking $`1\le u\le H`$ in the prescribed residue class. Divide $`u,v,B`$ by $`\gcd(u,v)`$ if necessary. Then $`uN,vH`$ are coprime and the new product is still powersmooth. The first size condition served only to find positive coefficients. Four-square decomposition for the padding can use [Pollack–Treviño, §4](https://www.pollack-math.net/finding4squares.pdf), which is unconditional. Use the division procedure to remove the padding. This gives polynomial cost in the bit lengths and representation costs in dimension at most eight, with potentially very large exponents. If a representation is rebuilt after arithmetic on maps, retain the original expressions for CRT evaluations to avoid recursive cost growth.

Work first on short Weierstrass models. If the raw first factor pulls back the invariant differential to $`\lambda\omega_E`$, postcompose with $`(x,y)\mapsto(\lambda^2x,\lambda^3y)`$ and compensate in $`\chi`$. The scalar is nonzero and available by evaluation on the tangent vector over dual numbers using the high-dimensional representation. If needed, identify the companion on auxiliary torsion prime to $`N`$ by $`\chi(\phi Z)=\gamma Z`$, which also fixes its sign. The result is the normalized Vélu map because an isomorphism of short models with differential 1 is the identity. Use the same short-to-long change on source and quotient to restore the input's first three coefficients. Vélu sums commute with this common change. These steps require signed maps, including the sign of the differential.

Now set

```math
B_0=\widehat\chi(T),\qquad U_Q=\phi Q=[H^{-1}\bmod N]\widehat\chi(\gamma Q).
```

Then $`\widehat\phi B_0=P`$, and for a basis $`P,Q`$ of $`E[N]`$ the point $`U_Q`$ generates $`\ker\widehat\phi`$. No rational division of $`P`$ by $`N`$ was required.

## Giving the fiber its exact radical labels

The convention here differs from [the offset calculation](cm20.md). In its notation $`h_{f,Y}\doteq K_{f,-Y}`$. On any of the curves let $`D_X=[O]-[-X]`$ in divisor notation. For an isogeny $`f`$ and target point $`Y`$, define a function up to a nonzero constant by

```math
\mathrm{div}\, h_{f,Y}=D_{\widehat f Y}-f^*D_Y .
```

This divisor is principal by the definition of the dual on $`\mathrm{Pic}^0`$. Write $`\doteq`$ for equality up to constant. Pullback gives $`h_{gf,Y}\doteq h_{f,\widehat gY}\,(h_{g,Y}\circ f)`$.

For $`\widehat\phi B=P`$, at a regular auxiliary point $`Z`$,

```math
\alpha_B=\frac{h_{\phi,B}(Z)}
                 {h_{\phi,B}(Z+P)\,x_{\rm Tate}(Z+P)} .
```

Here the coordinate is on the **input Tate curve**. To see the precise convention, in the [calibrated trace](selected-root-isogenies.md#the-cocycle-and-the-selected-branch) $`H_N`$ has this divisor for Decru's $`B=P'_\alpha`$ and satisfies $`H_N(Z)=\alpha x_{\rm Tate}(Z+P)H_N(Z+P)`$. Equivalently, in [Decru 2026/2595](https://opencryptology.org/2026/2595), divide Proposition 3.11 at $`k=1`$ by $`K_\Lambda(z,z_0)`$. The adjacent multiplier is

```math
\varepsilon\frac{K_\Lambda(z+z_0,z_0)}{K_\Lambda(z,z_0)}
=-\varepsilon\,\frac{\sigma(z_0)^2}{\kappa_0^2}\,x_{\rm Tate}(z+z_0)
=-\beta x_{\rm Tate}(z+z_0).
```

The quotient of Kronecker functions on the right of the distribution relation gives the indicated divisor. The identity specializes on the smooth selected-root cover of §3.4. Indeed the relative degree-zero divisor defining $`h`$ has trivial class fiberwise, so its line bundle is locally pulled back from the base by cohomology and base change. In the ratio the local scalar cancels. The divisor of the translation ratio equals that of $`x_{\rm Tate}(Z+P)`$, so their quotient is a unit from the base. Equality in characteristic zero thus suffices. This fixes both the sign and the absolute label.

Let $`g_{X,Y}`$ denote the Miller chord quotient of divisor $`[X]+[Y]-[X+Y]-[O]`$. Since $`D_{X+Y}-D_X-D_Y=\mathrm{div}\,g_{-X,-Y}`$, adding $`U_Q`$ to $`B`$ multiplies its label by the translation ratio of $`h_{\phi,U_Q}`$ independently of $`B`$. Factors pulled back by $`\phi`$ cancel in every such ratio. Applying the composition rule to $`\chi\phi`$ and $`\widehat\phi\phi`$ gives

```math
\alpha_0=\alpha_{B_0}=
 \frac{h_{\gamma,T}(Z)}{h_{\gamma,T}(Z+P)x_{\rm Tate}(Z+P)},\qquad
\zeta=\frac{\alpha_{B_0+U_Q}}{\alpha_0}=
 \frac{h_{[N],Q}(Z)}{h_{[N],Q}(Z+P)} .
```

Thus $`\alpha_{B_0+[i]U_Q}=\alpha_0\zeta^i`$. With a basis, $`\zeta`$ is primitive by Decru's bijection. Solve $`\zeta^i=\alpha/\alpha_0`$ and return $`P'_\alpha=B_0+[i]U_Q`$. Even without a certified basis any verified solution yields the correct point.

For clarity, write $`P'_\alpha=(r,t)`$ on the long quotient and $`s`$ for its tangent slope. With $`a_1=1-c,\ a_2=a_3=-b`$ and quotient coefficient $`a'_4`$, put

```math
s=\frac{3r^2+2a_2r+a'_4-a_1t}{2t+a_1r+a_3},\qquad
u=\frac{2t+a_1r+a_3}{r-x(2P'_\alpha)},\quad
b'=\frac{x(2P'_\alpha)-r}{u^2},\quad c'=1-\frac{a_1+2s}{u}.
```

The change from the next Tate curve is $`x=u^2X+r,\ y=u^3Y+su^2X+t`$ (Decru, Lemma 2.2). Exact order at least four ensures nonzero denominators.

## Computing the ratios with the small maps

We give details because fast evaluation of point images alone does not specify the scalar in the translation formula. Use short models for this calculation. Normalize $`g_{X,Y}`$ to leading coefficient one at infinity in $`-x/y`$. For an ordinary secant or tangent it is the line height minus $`y`$, divided by $`x-x(X+Y)`$. Use $`x-x(X)`$ for an inverse pair of finite points and 1 for an identity argument. Then

```math
h_{f+g,T}(Z)\doteq h_{f,T}(Z) h_{g,T}(Z)
 \frac{g_{-\widehat f T,-\widehat g T}(Z)}
      {g_{-T,-g(Z)}(f(Z))}.
```

Indeed, for addition $`m`$ on the target, the divisor of $`1/g_{-T,-Y}(X)`$ on the product is
$`\mathrm{pr}_1^*D_T+\mathrm{pr}_2^*D_T-m^*D_T`$.
The generic $`Y`$ slice gives the first and last terms. The generic $`X`$ slice has divisor $`[O]+[-T-X]-[-T]-[-X]`$ in $`Y`$ by the chord equation. In particular the pole at $`Y=-T`$ comes from the vertical limit of the moving line. Together the slices determine every component. Pull back by $`(f,g)`$ and use the chord divisor on the source. Take $`h_{f,O}=1`$, $`h_{1,T}=1`$ for the identity map, and $`h_{-f,T}\doteq h_{f,-T}`$. Omit zero terms and avoid identically zero partial sums. The four maps from the minimizing pair are independent over $`\mathbb Q`$ by their nonzero commutator norm and the matrix determinant identity. Signed binary chains now suffice for all linear combinations and for $`[N]`$.

For separable maps of degree $`d\le4M`$ one can form the divisor directly from the kernel and a preimage of $`-T`$. A degree-zero principal divisor written as two point lists of equal length has equal group sums. Taking the quotient of the two accumulated chord products therefore realizes it. A single preimage has extension degree at most $`d`$ by factoring the fiber, and the full kernel lies in a torsion extension of degree polynomial in $`d`$. No coprimality with $`N`$ is needed. For relative Frobenius use the Miller function

```math
h_{F,T}\doteq f_{p,-T^{1/p}},\qquad
\mathrm{div}\, f_{a,V}=a[V]-[aV]-(a-1)[O],
```

since $`\widehat F T=[p]T^{1/p}`$. Binary Miller evaluation costs $`O(\log p)`$ field operations. Composition handles $`J_i`$ and products. Apply the composition rule at each factor of a chain, pushing the argument forward and the target mark backward by duals. These rules allow computing **ratios** of evaluations over separate auxiliary extensions. Each ratio descends to the field of its arguments, since the divisor is rational and scalar choices cancel.

Reject auxiliary points where a displayed factor, chord or intermediate evaluation has a zero, pole or exceptional denominator. Use the stated constant or tangent cases for identities that hold identically. The number of bad geometric points is bounded by a polynomial in $`p,N,M`$. Indeed each intermediate map has polynomially bounded degree by the norm triangle inequality, and each chord condition involves a bounded number of such maps. Chord products on small fibers add only polynomially many tests, and reuse in binary chains needs only logarithmically many distinct steps. An extension of degree $`O(1+\log(NM)/\log p)`$ suffices here by the Hasse bound, taking the constant large enough to have more than twice this bound in points. Random trials therefore have bounded expected cost. This also avoids needing regular auxiliary points over a small base field.

## A projector for composite degrees

This variant also works for primes. Here $`R`$ denotes a residual degree local to this note. Write $`N=SR`$ where $`S`$ contains the full prime powers of $`N`$ supported on $`6D`$. Trial division up to $`\max(3,D)`$ suffices. Thus $`(S,R)=1`$. Write $`P=P_S+P_R`$ by CRT. Form $`\rho:E\to E_0`$ with kernel $`\langle P_S\rangle`$ as a chain of small prime-degree maps. The first three coefficients and differential are retained at each step.

If $`R>1`$, the four matrices $`1,J_1,J_2,J_1J_2`$ span the full matrix ring modulo $`R`$ because the determinant is a unit. In a trial basis $`P_R,Q_R`$, where $`Q_R`$ is the CRT component of a uniform $`Q\in E[N]`$, solve for the diagonal matrix $`\mathrm{diag}(0,1)`$. Lift its coefficients so that $`X\equiv 1\bmod S`$ by CRT. For correctness we check the following conditions directly, even when the trial basis has not been certified.

```math
X(P_R)=O,\qquad \mathrm{tr}X\equiv1\bmod R,\qquad
X\equiv1\bmod S .
```

Take $`\gamma_0=X+[aN]`$. The expression
$`H=\deg X/R+aS\mathrm{tr}X+a^2NS`$
can be made 1 modulo $`R`$ by a linear equation. It is already a unit modulo $`S`$. Adding 0, $`R`$ or $`2R`$ to $`a`$ avoids the at most two roots modulo $`p`$. If $`R=1`$, take $`\gamma_0=1,\ H=1`$ directly.

Put $`\gamma=\rho\gamma_0`$. Then $`\gamma P=O`$ and $`\deg\gamma=NH`$. To find $`T`$, first lift $`P_S`$ along the duals of the small factors of $`\rho`$ in forward chain order. At a prefix of degree $`b`$ with map $`\rho_b`$, every lift $`Y`$ satisfies

```math
[S]Y=[S/b]\rho_b(P_S)=O
```

because $`[S/b]P_S`$ is in the prefix kernel. Thus the lifts are rational and can be obtained by factoring small fibers. Add $`[S^{-1}\bmod R]\rho(P_R)`$ to the final lift, omitting this term for $`R=1`$. This gives $`\widehat\rho T=P`$ and $`\widehat\gamma T=P`$ since $`\widehat{\gamma_0}`$ fixes both components. Apply the splitting and label formulas unchanged. A trace $`\tau`$ merely invertible modulo $`R`$ works as well by replacing $`S^{-1}`$ with $`(S\tau)^{-1}`$ in the lift.

The coordinate computations modulo $`R`$ and the last label logarithm use only a constant number of field logarithms. Project the latter into the coprime $`S`$ and $`R`$ parts by powering and combine by CRT. For the factored $`S`$ part, check that $`\zeta^R`$ has order $`S`$, restarting if needed. Ordinary prime-power digit lifting and small tables then suffice. Below we explain how to certify the basis within the stated bit bound. We assume the stated exact order of the input point, as in the general theorem.

## Bit cost of the field logarithms

The [quadratic-field bound and references in Theorem 6](cm20.md#cost-examples-and-antecedents) apply to arbitrary $`\mathbb F_{p^2}`$ here. We invoke Lovorn's rigorous result as reported in the *Handbook of Applied Cryptography*, §3.12, and by [Lovorn Bender–Pomerance, pp. 221–222](https://math.dartmouth.edu/~carlp/PDF/paper115.pdf) and Pomerance. This replaces any need for smoothness or random-matrix heuristics. For clarity, factor $`p^2-1`$ within the rigorous expected $`\exp(O(\sqrt{L\log L}))`$ bit bound (e.g. [Lenstra–Pomerance](https://doi.org/10.1090/S0894-0347-1992-1137100-0)), find a generator by order tests, and take two full-field logarithms. For $`g^i=y`$ in a subgroup, solve the resulting linear congruence modulo $`p^2-1`$ and verify. This works even for repeated prime powers in the group order. The bit cost includes changes between explicit finite-field representations.

No factorization of the large part $`R`$ is required by the **projector and splitting** construction. The field-logarithm implementation just described does make a factorization available. One may use it to certify that $`e_N(P,Q)`$ has order $`N`$ before computing any coordinates. Project a uniform rational point by $`[(p+\epsilon)/N]`$. The success probability for a complement is $`\varphi(N)/N\ge 1/(1+\log_2 N)`$. This proves the stated expected bound. Root extraction remains separate.

## Supplied maps in the efficient representation model

Here we specify a stronger input interface and its consequences separately. Let $`N=\ell\ge5`$ be prime. Suppose two **geometrically noncommuting** endomorphisms are supplied with degrees and efficient signed evaluation over extensions in Robert's sense. A polynomial number of operations on efficient representations and logarithms in $`\mu_\ell(k)`$ suffices for the complete step. Polynomial here is in $`\log p`$, the input sizes and the degree bit lengths. The maps need not already be noncommuting on $`E[\ell]`$. A point table on $`E(k)`$ gives no such extension interface. The curve-input proof above is independent of the next two arguments. The field logarithms are charged as above. A bound of $`\ell^{o(1)}`$ here assumes both $`p=\ell^{O(1)}`$ and subpolynomial input sizes and evaluation costs.

**Local division.** For supplied endomorphisms $`A,B`$, the four elements $`1,A,B,AB`$ are rationally independent. Apply the determinant identity on a rational Tate module, where the commutator determinant is its positive degree. Noncommutation is testable by degree recovery. If their images on $`E[\ell]`$ are dependent, lift a relation with one coefficient 1 and other coefficients between 0 and $`\ell-1`$. Replace the element at that position by the lifted combination divided by $`[\ell]`$. This is integral because the combination kills the torsion. It divides the positive integral Gram determinant by $`\ell^2`$. Repeating reaches full span in a number of iterations bounded by the bit length of the initial determinant. Degrees grow by at most a constant factor per iteration by the norm triangle inequality. To avoid nested evaluation costs keep rational coordinates on the four original maps, with denominators powers of $`\ell`$. On auxiliary CRT torsion prime to $`\ell`$ these denominators are invertible. Recover fresh high-dimensional representations from these evaluations and degrees, as in Robert's Corollary 5.22 and Proposition 6.6. Degree and Gram computations use the original maps. Solve for a projector and split as before.

**Recovering the scalar from a represented quotient.** It remains to justify how an efficient representation can supply the label of $`B_0`$ when no short chord expression for $`\gamma`$ was supplied. We give the details for odd $`\ell`$. Use Robert's Theorem 5.19 to embed the computed $`\phi`$ in an isogeny on $`X=E^4\times(E')^4`$,

```math
\Phi=\begin{pmatrix}A_0&-\widehat\phi\,1_4\\
\phi\,1_4&A_0^t\end{pmatrix},\quad
A_0^t A_0=(b-\ell)1_4,\qquad
\Phi^\dagger\Phi=\Phi\Phi^\dagger=[b].
```

Here $`b>\ell`$ is a product of distinct small primes greater than 16 avoiding $`p\ell`$, $`A_0`$ is the integer four-square matrix and $`\dagger`$ denotes the polarized dual. In this paragraph $`b`$ is an auxiliary multiplier. Use level-four embeddings, with the product of the $`|4[O]|`$ embeddings at the ends. We explain below how to evaluate a **homogeneous** lift of $`\Phi`$ of degree $`b`$, up to one common constant.

Put $`W`$ equal to $`B_0`$ in the first $`E'`$ slot and zero elsewhere, $`V=[b^{-1}\bmod\ell]\Phi^\dagger W`$. Then $`\Phi V=W`$ and the first $`E`$ coordinate of $`V`$ is $`v=[b^{-1}\bmod\ell]P`$. Take product linear sections $`s_0,s_1`$ on source and target with divisor $`4[O]`$ on the first $`E`$ and first $`E'`$ factor respectively. On the other factors choose sections avoiding any constant arguments below. With homogeneous coordinates $`\mathbf x`$ for $`x`$ define

```math
q(x)=\frac{s_1(\widetilde\Phi(\mathbf x))}{s_0(\mathbf x)^b},\qquad
\iota Z=(Z,0,\ldots,0).
```

The coordinate scaling cancels. Since the two target arguments differ only by $`W`$, the divisor on $`E`$ of $`q(\iota Z+V)/q(\iota Z)`$ is $`4(bD_v-\phi^*D_{B_0})`$. Hence

```math
h_{\phi,B_0}(Z)^4 \doteq
 f_{b,-v}(Z)^4\frac{q(\iota Z+V)}{q(\iota Z)} .
```

This yields $`\alpha_0^4`$ by the translation formula. Combine with the known $`\alpha_0^\ell=\alpha^\ell`$ by Bézout. If $`4s+\ell t=1`$, take $`(\alpha_0^4)^s(\alpha^\ell)^t`$. The character is computed by the elementary multiplication formula. No choice among four scalar roots is implicit. Take a regular $`Z`$ by rejection. With sections avoiding the constant arguments, the excluded zeros and poles are bounded by $`O(b+\ell)`$ by pullback to the two translated elliptic curves, including the evaluation at $`Z+P`$. Intermediate Miller charts can add $`O(\log b)`$ fixed chord tests.

**Why a homogeneous lift is available.** Use the prime steps of the high-dimensional decomposition (Robert, Lemma 5.7), of multipliers $`r\mid b`$, on principally polarized eightfolds. Take $`\mathcal L_i`$ to be the fourth power of a symmetric principal bundle at each stage, with a compatible level-four theta basis. This fourth power does not depend on the symmetric representative. Each step pulls the next bundle back to $`\mathcal L_i^r`$, since the symmetric principal representatives can differ after pullback from the prescribed power only by two-torsion in $`\mathrm{Pic}^0`$. Work over a bounded auxiliary extension for the level structures. The initial level structure is fixed-size torsion data on elliptic factors. The odd steps transport it, and CRT kernels are evaluated separately as in the decomposition theorem. Equivalently, descent of the fourth power through an odd kernel has this same symmetric bundle class, since pullback along an odd isogeny is injective on two-torsion. No single extension containing the full $`b`$-torsion is required.

The coordinate monomials of degree $`d'`$ span $`H^0(\mathcal L_i^{d'})`$ for $`d'\ge16`$. Indeed [Mumford, *On the Equations Defining Abelian Varieties I*, §4, Theorem 1 and its corollary](https://www.dam.brown.edu/people/mumford/alg_geom/papers/1966c--EqDefAVIcomp-GT.pdf) give this for powers of two, including 16. For $`n\ge16`$, the multiplication by degree-one sections onto degree $`n+1`$ is surjective by the Castelnuovo–Mumford lemma, since $`H^i(\mathcal L_i^{n-i})=0`$ for $`i>0`$ by ample vanishing on abelian varieties of dimension eight. Thus each true step admits a basepoint-free tuple of degree-$`r`$ forms.

Interpolate by linear equations requiring projective agreement on samples, with a certificate that evaluation of the degree-$`2r`$ monomials has rank $`(8r)^8`$, the section dimension by Riemann–Roch. Cross-products against a true tuple then vanish identically. Any solution nonzero on some sample differs from that tuple on the variety by a global regular function, hence by a constant, because the true tuple has no base points. For the final step one may sample the desired output in product coordinates directly using the displayed matrix $`\Phi`$ on the original inputs. This incorporates the final polarized identification.

Obtain samples by pushing independent uniform points of $`X`$ through the prefix of multiplier $`a`$. Any nonzero degree-$`2r`$ section pulls back to a nonzero section of external degree $`8ra`$ on each elliptic factor. By induction on the factors, its vanishing probability is at most $`8\cdot8ra`$ divided by the smaller elliptic group size. Take an extension of polynomial bit size to make this below $`1/2`$. Until full rank, some nonzero section vanishes on the samples so far, so each further sample raises the rank with probability at least $`1/2`$. Use interpolation over a common field for the samples and level structures. Its degree can be a constant here, since one can stop the small-prime product as soon as $`b>\ell`$, so $`b`$ is at most $`\ell`$ times a polynomial in $`\log p`$. Separately, adjoining the torsion for one step and taking the composita needed in Robert’s decomposition costs polynomial extension degree. The dimension is fixed and the primes are polynomial in the input bit size. Compose the interpolated lifts as a circuit without expanding the composite. This proves polynomial cost, with no practical efficiency assertion.

## Checks and a failed shortcut

Run from the repository root, with assertions enabled.

```sh
python -m pip install python-flint==0.9.0
python check_small_endomorphisms.py
```

For each row the [checker](check_small_endomorphisms.py) enumerates every cyclic subgroup of order $`N`$, every generator $`P`$ of it and every radical root. Counts are $`N^3\prod_{r\mid N,\ r\ {\rm prime}}(1-r^{-2})`$. The rank column is for $`1,J_1,J_2,J_1J_2`$ on the largest prime divisor's torsion.

| $`p`$ | $`\epsilon`$ | $`N`$ | $`D`$ | $`(m_1,m_2)`$ | Rank | Signed outputs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | −1 | 5 | 3 | (1,1) | 4 | 120 |
| 11 | −1 | 5 | 4 | (1,1) | 4 | 120 |
| 59 | +1 | 5 | 12 | (1,3) | 4 | 120 |
| 1709 | +1 | 5 | 75 | (1,19) | 3 | 120 |
| 103 | +1 | 13 | 15 | (2,2) | 4 | 2,184 |
| 157 | −1 | 13 | 15 | (2,2) | 4 | 2,184 |
| 263 | +1 | 11 | 23 | (2,3) | 4 | 1,320 |
| 389 | +1 | 13 | 23 | (2,3) | 4 | 2,184 |
| 137 | +1 | 23 | 23 | (2,3) | 3 | 12,144 |
| 149 | +1 | 5 | 23 | (2,3) | 4 | 120 |
| 839 | +1 | 5 | 95 | (5,6) | 3 | 120 |
| 29 | +1 | 10 | 11 | (1,3) | 4 | 720 |
| 83 | +1 | 14 | 11 | (1,3) | 4 | 2,016 |
| 251 | +1 | 21 | 15 | (1,4) | 4 | 8,064 |
| 149 | +1 | 25 | 23 | (2,3) | 4 | 15,000 |
| **Total** | | | | | | **46,536** |

At $`(103,13)`$ both $`J_i`$ lack eigenlines. At $`(137,23)`$ the algebra has rank three and the common line is included. At $`(1709,5)`$ the conductor is divisible by $`\ell`$, with $`\ell^2\mid D`$. Only the row $`(149,5)`$ has $`N^2\mid p+\epsilon`$.

**Why the shortest connection can fail when paired with a small endomorphism.** Let $`C`$ be $`C_0`$ shifted to centered trace. Direct multiplication gives

```math
[C,J_1]=hJ_1-2m_1J_2,\qquad [C,J_2]=2m_2J_1-hJ_2
```

with brackets denoting additive commutators. Over $`\mathbb F_{839}[z]/(z^2-z+11)`$ take

```math
E:\quad y^2=x^3+(689z+225)x+(50z+261).
```

Here $`j=270z+459`$. The search through degree six gives one map of degree five and two of degree six up to sign, with no smaller connection. All the torsion needed for this assertion is rational since $`1,\ldots,6`$ divide 840. For the minimizing pair $`\lvert h\rvert=5`$. Modulo five, $`C,J_1`$ commute and generate only a two-dimensional algebra, with $`C`$ nonscalar of repeated eigenvalue. Every singular element in it has trace zero. Replacing $`J_1`$ by $`J_2`$ gives rank three, as does using $`J_1,J_2`$ directly. This is an obstruction to the unmodified first choice only.

**Scope of the computation.** The small class polynomials or explicit $`j`$ seed the curves. The search itself uses Vélu maps from the conjugate and includes post-isomorphisms up to sign. For degrees with incomplete rational auxiliary torsion in the fixtures, a gcd on the primitive division polynomial rules out the target $`j`$ over the algebraic closure. For the lift the tests use the alternative pair $`C,J_i`$ with nonzero commutator from the same search. For $`J=J_i`$, $`n=\deg C`$, $`t=\mathrm{tr} C`$, the norm is

```math
\deg(a+bC+(c+dC)J)=q(a,b)+pm_i q(c,d),\qquad q(x,y)=x^2+txy+ny^2,
```

since $`JC=\bar C J`$ and the two summands are orthogonal.

The checker uses torsion tables and expands the dual of the lift for degree $`R`$ (take $`R=N`$ in prime tests). Intersecting its kernel with the $`H`$-torsion by polynomial gcd recovers the kernel of the dual complement. The latter map has differential $`d\gamma_0/H`$. For the three mixed tests the small factor is placed last on the output side. Specifically if $`\gamma_0=\chi_R\phi_R`$, let $`\sigma`$ quotient by $`\phi_R\langle P_S\rangle`$. Then $`\chi\sigma=\rho\chi_R`$, so $`\widehat\chi\rho=\sigma\widehat{\chi_R}`$ by duality and cancellation. The checker uses a small-part lift $`Y`$ and sets $`T=\rho Y`$, so $`[S]Y=\widehat\rho T`$. For $`(p,N)=(29,10)`$ the lift needs $`\mathbb F_{29^4}`$, and the checker verifies descent to $`\mathbb F_{29^2}`$. The other two tests have rational $`S^2`$-torsion.

The resulting normalized coefficients are compared with direct Vélu sums on both short and Tate models. The checker tests the dual equation and compares both signed coordinates, all four change coefficients and the next Tate parameters with Decru (6)–(9). Separately at $`p=439,\ell=11`$ it tests the fourth-power label identity on two elliptic slices of the dimension-two embedding with multiplier $`6^2+11=47`$. Three marked inputs each give 427 regular evaluation checks, excluded from the table. These are small algebraic checks. The general high-dimensional splitting, eight-dimensional interpolation and asymptotic logarithm algorithm are outside the implementation.

## Relation to prior work

* The [existing comparison](PRIOR_ART.md) applies. Castryck–Decru–Vercauteren and Decru give the radical problem and correspondence. Decru [2026/2595](https://opencryptology.org/2026/2595) and [2026/2661](https://opencryptology.org/2026/2661) supply the general formulas and linear direct arithmetic comparison, with root extraction separate. These arithmetic counts give no lower bound. [Square-root Vélu](https://arxiv.org/abs/2003.10118) already computes quotients and forward images.
* The torsor and cubical viewpoint is due to earlier work, in particular Robert's [geometric Tate pairing](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/geometric_tate_pairing.pdf), Theorem 5.5 and Remark 5.6, and [cubical arithmetic](https://opencryptology.org/2024/517), §6.2.3. The high-dimensional representation, division and splitting machinery belongs to Robert and related work, including [Page–Robert, §6](https://www.normalesup.org/~robert/pro/publications/articles/group_action.pdf) on horizontal evaluation and [Herlédan Le Merdy–Wesolowski, §4](https://opencryptology.org/2023/1448) on division. See also Robert's Examples 6.12–6.14 on prescribing degrees, ideals and Frobenius splitting.
* [Love–Boneh](https://arxiv.org/abs/1910.03180), Definition 1.1 and Proposition 2.3, treat the small-endomorphism locus. [Chenu–Smith](https://arxiv.org/abs/2107.08832), Definition 1, Proposition 1 and Definition 4, give the conjugate structures, associated endomorphisms, crossroads and recognition methods. [Shibata–Onuki–Takagi](https://opencryptology.org/2026/576) give a radical degree-three precedent for degree-two structures.
* For the geometry of conjugate maps see [Aubry–Vincent](https://arxiv.org/abs/2602.05284), §2.1 and Theorem 1.1, [Aubry–Oyono–Vincent](https://arxiv.org/abs/2607.14624), Proposition 3.1 and Theorem 4.2, and [Ouyang–Wei–Xu](https://opencryptology.org/2026/2677), §5, especially (5.3). The last already gives the two-map quaternion relations and order discriminant. A bound on the shortest single connection alone would not provide this algorithm. For the isogeny-function laws see also [Stange](https://arxiv.org/abs/2503.15428).

The contribution proposed here is the bounded search for a pair that works on every odd torsion prime, the weaker projector test, and their combination with absolute label recovery and a charged logarithm step. These results have not been independently peer reviewed. We make no global priority claim.
