# A prime-degree pointed step via the complementary Frobenius isogeny

The complementary-degree construction has direct prior art. Onuki and Takagi identify the degree-four ideal-class representative for the full odd product in their CSIDH setting and give formulas for the resulting action (Corollary 2 and Theorem 7). Houben uses complementary factors of known endomorphisms, including Frobenius, in a more general class-group algorithm. The calculation below recovers the unique rational marked point and supplies an independent test for factor descent. [Onuki–Takagi, ePrint 2019/1209](https://eprint.iacr.org/2019/1209) · [Houben, ePrint 2025/847](https://eprint.iacr.org/2025/847)

## Result

Let $`p\gt 3`$ be prime with $`p\equiv3\pmod4`$, and let $`E/\mathbb F_p`$ have trace zero and be given in short Weierstrass form. Take an odd prime $`\ell`$ dividing $`p+1`$, a point $`P\in E(\mathbb F_p)`$ of order $`\ell`$, and write $`p+1=\ell d`$ with $`\gcd(\ell,d)=1`$. Given the factorization of $`d`$, one can compute the normalized Vélu quotient and its unique rational dual preimage of $`P`$ using isogenies whose degrees are the prime factors of $`d`$, with multiplicity. The conversion of this marked quotient to the repository's Tate normal form requires $`\ell\ge5`$.

When $`p=4\ell-1`$, two degree-two isogenies suffice, alongside $`O(\log p)`$ expected field operations. This is a statement about inputs satisfying these conditions; it does not assume that there are infinitely many such prime pairs.

## Proof

Write $`\pi`$ for the $`p`$-power Frobenius and $`\phi:E\to E'`$ for the normalized quotient by $`\langle P\rangle`$. Trace zero gives $`\widehat\pi=-\pi`$ and $`(1-\pi)(1+\pi)=[p+1]`$. The separable endomorphisms $`1-\pi`$ and $`1+\pi`$ are dual and each has degree $`p+1`$. Since $`(1-\pi)(P)=O`$, there is an isogeny $`h:E'\to E`$ of degree $`d`$ such that

```math
\begin{aligned}
h\circ\phi&=1-\pi,\\[2pt]
\widehat\phi\circ g&=1+\pi,\\[2pt]
g&=\widehat h:E\to E'.
\end{aligned}
```

Thus $`\ker g`$ is a subgroup of order $`d`$ in $`\ker(1+\pi)`$. The latter group has order $`\ell d`$ and corresponds to the rational points of the quadratic twist. By coprimality its subgroup of elements of order dividing $`d`$ is precisely $`\ker g`$; it need not be cyclic.

Construct the normalized isogeny $`g_0`$ with this kernel by successively taking quotients by prime-order subgroups and forwarding residual kernel elements. In short Weierstrass form, $`g=I_\ell\circ g_0`$, where $`I_u(x,y)=(u^2x,u^3y)`$. Indeed, $`1+\pi`$ has differential multiplier $`1`$ and $`\widehat\phi`$ has multiplier $`\ell`$, forcing the final isomorphism to have multiplier $`1/\ell`$. The scaling sends the coefficients $`(A_0,B_0)`$ to $`(\ell^4 A_0,\ell^6 B_0)`$. To recover the point, take $`m=(\ell+1)/2`$. Because $`\pi(P)=P`$,

```math
\begin{aligned}
R&=g([m]P),\\[2pt]
\widehat\phi(R)&=(1+\pi)([m]P)\\[2pt]
&=[2m]P=P.
\end{aligned}
```

The dual kernel is the Cartier dual of $`\langle P\rangle`$, hence isomorphic to $`\mu_\ell`$. Since $`\gcd(\ell,p-1)=1`$, it has no nontrivial $`\mathbb F_p`$-point: $`R`$ is the unique rational lift. Also, the map $`x\mapsto x^\ell`$ permutes $`\mathbb F_p`$, so there is a unique base-field radical choice.

For $`\ell\ge5`$, write $`R=(r,t)`$ on $`y^2=x^3+A'x+B'`$. The Tate parameters and change from Tate coordinates $`(X,Y)`$ to the normalized short model are

```math
\begin{aligned}
s&=\frac{3r^2+A'}{2t}, & u&=\frac{2t}{3r-s^2},\\[2pt]
b'&=-\frac{2t}{u^3}, & c'&=1-\frac{2s}{u},\\[2pt]
x&=u^2X+r, & y&=u^3Y+s u^2X+t.
\end{aligned}
```

Here $`t=0`$ would force order two. If $`3r-s^2=0`$, the tangent meets the cubic three times at $`R`$, forcing order three.

For a residual prime $`r`$, let $`r^v`$ be the exact $`r`$-part of $`p+1`$. Generate a uniform rational point on the original twist, multiply by $`(p+1)/r^v`$, and push it through the preceding chain. If the remaining $`r`$-group is nontrivial, a uniform sample is nonzero with probability at least one-half. Repeatedly multiply a nonzero sample by $`r`$ until the last nonzero point has order $`r`$. This handles rank-two rational $`2`$-torsion. For sampling affine points, choose a uniform abscissa and random sign; reject invalid abscissas and the duplicate sign for ordinate zero. The square root for $`p\equiv3\pmod4`$ uses exponentiation. Recomputing all prefixes gives the loose expected field-operation bound $`O((B+\log p)(1+\log p)^2)`$ when $`d`$ is $`B`$-smooth. For $`d=4`$ only a constant number of rounds is needed.

## Reproducible checks

Run `python complement_check.py` for direct degree-$`\ell`$ Vélu and dual checks over 29 small prime fields (120 fixtures). Run `python large_prime_step.py` for a 256-bit prime-degree case in which source and target are non-isomorphic:

```math
\begin{aligned}
\ell&=46921\cdot 2^{240}+1,\\[2pt]
p&=4\ell-1,\\[2pt]
E&:\ y^2=x^3+x.
\end{aligned}
```

The large test uses no point enumeration or degree-$`\ell`$ Vélu. The complementary twist subgroup is cyclic of order four. The program evaluates two forward $`2`$-isogenies and their duals for the independent check $`[2]\widehat g(R)=[4]P`$, equivalent to $`\widehat\phi(R)=P`$ on these rational $`\ell`$-torsion points. It verifies the primality of $`\ell`$ by Pocklington with witness $`3`$ and known factor $`2^{240}`$ of $`\ell-1`$. Over the candidate modulus $`p`$, it verifies an affine point of exact order $`\ell`$ using invertible-denominator additions on a nonsingular curve. Hasse's bound at a hypothetical prime factor at most $`\sqrt p`$ then proves $`p`$ prime.

The Frobenius eigenspaces and dual-isogeny identities are classical. This calculation checks the selected rational point independently on these trace-zero fixtures.
