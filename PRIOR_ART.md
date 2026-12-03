# Prior work and the scope of the selected-root results

Literature assessment completed 4 December 2026. This compares mathematical contributions and complexity bounds, rather than textual similarity. We found no earlier statement of the complete algorithms and bounds below in the papers inspected. That supports a qualified originality claim for the explicit construction, not a guarantee of worldwide priority. This research draft has not received independent peer review.

## The problem being compared

The input is a smooth Tate curve with a point $`P=(0,0)`$ of exact order $`N\ge4`$, in characteristic prime to $`2N`$, and one particular root $`\alpha=-\beta`$ in Decru's convention. The output is the normalized Vélu codomain, the **same signed point** $`P'_\alpha`$, its next Tate parameters and coordinate change. Producing some point with $`\widehat\phi(P')=P`$, or only the quotient's $`j`$-invariant, is a different output specification. Root extraction and integer factorization are charged where required. The output excludes an expanded rational map of degree $`N`$.

The [current note](selected-root-isogenies.md) states a general-field bound $`\widetilde O(\log^2 N+\sum_i\sqrt{d_i})`$ for a supplied decomposition $`N=\prod_i d_i`$, and an expected finite-field bit bound $`(1+\sqrt R)(\log q)^{O(1)}`$, where $`R=P^+(\gcd(N,q-1))`$. Here $`P^+(m)`$ is the largest prime factor of $`m\gt 1`$, with $`P^+(1)=1`$. The latter uses established high-dimensional isogeny algorithms. Here $`q`$ is the size of the actual working field containing the selected root.

## What is inherited and what is added

| Contribution or ingredient | Closest inspected prior work | Assessment for this repository |
| --- | --- | --- |
| One radical labels the next kernel point, which is a preimage under the dual | Castryck–Decru–Vercauteren [1]; Decru [2] | Established problem and correspondence. No priority claim. |
| Quotient curve and forward point images in square-root degree cost | Bernstein–De Feo–Leroux–Smith [4] | Established square-root Vélu. The claim here additionally requires the exact radical-selected signed dual preimage. |
| Evaluate the complete selected-root step in $`\widetilde O(\sqrt N)`$ additional field operations | Decru [2,3] gives all-degree formulas with linear arithmetic cost | No same-output, same-cost algorithm located. The contribution is their fast evaluation with input-dependent preprocessing included. |
| Preserve one original radical through a factor chain and achieve the sum-of-square-roots bound | Decru [2, §6] already discusses composite-degree radical steps; ordinary factor chains and balanced schedules are standard | No earlier explicit full selected-root bound located. The proposed addition is the calibrated subgroup trace, signed jet readout and exact scalar update. |
| Interpret a radical as a theta/cubical lift and relate it to an isogeny fiber | Robert [5,6] | Established geometry. Neither the correspondence nor the abstract use of a scalar lift is a contribution of this work. |
| Unique rational radical and horizontal ideal when $`\gcd(N,q-1)=1`$ | [1, §5.1, Lemma 8] | Already explicit in 2020. Not a new finite-field discovery. |
| Polynomial-time horizontal quotient algorithms | Robert [7, Example 6.14]; Page–Robert [8, §6] | Established machinery. The latter assumes a supplied degree factorization and the stated horizontal setting. These results substantially overlap the unmarked special cases of our finite-field theorem. |
| Residual quotient without factoring its composite degree, and inverse dual on all rational points | [7, Propositions 6.4, 6.11] supplies the splitting and dual operations | The explicit shift, sampling bound and rational-group inverse are a reduction using those theorems. No earlier identical construction located. Treat it as an application and extension of their machinery. |
| A full chosen-branch algorithm with cost controlled by $`P^+(\gcd(N,q-1))`$ | Combine [7,8] with partial selected-root descent and bounded integer-factor searches [9] | No identical end-to-end statement located. The proposed contribution is this combination with preprocessing, normalization and root-field costs made explicit. |
| General ascending or repeated-eigenvalue kernels | [7, Example 6.14]; Galbraith–Gilchrist–Robert [10] | Our polynomial residual reduction requires the degree to be coprime to $`q-1`$. It does not establish a polynomial-time solution for the excluded kernels, or a lower bound for other algorithms. |

In particular, the finite-field theorem should not be advertised as the first polynomial-time algorithm for horizontal isogenies, or as a new high-dimensional splitting algorithm. The strongest originality case is the concrete complete selected-root evaluator and its factor-sensitive analysis. The finite-field theorem is a second, explicitly attributed reduction.

## Additional related results checked

Kunzweiler et al., *Radical 2-isogenies and cryptographic hash functions in dimensions 1, 2 and 3*, §§4.1 and 4.3, gives concrete 4- and 8-isogeny precedents and discusses extension to higher powers of two. [Author-hosted paper](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/thetaCGL.pdf).

Pribanić, *Radical isogenies and modular curves*, treats modular interpretations and a question about $`X_0(N)`$, rather than the end-to-end asymptotic evaluation bound claimed here. [arXiv:2210.12840](https://arxiv.org/abs/2210.12840).

Udovenko, *Cyclic isogeny walks on genus-zero modular curves*, ePrint 2026/2589, organizes small-degree modular and radical representations. Its stated scope differs from arbitrary-degree selected-root evaluation. [Paper](https://opencryptology.org/2026/2589).

Panny–Robert–Sferlazza, *Hensel-lifting black-box algorithms and fast trace computation for elliptic-curve endomorphisms*, Appendix A, discusses radical and other isogeny representations and differential data. It does not supply the general selected-root complexity theorem here. [Author-hosted paper](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/lifting_traces.pdf).

The earlier [factored-degree comparison](factor_descent/PRIOR_ART.md) records additional balanced-chain and complementary-degree precedents. Its CSIDH-family checks remain specializations, not general new quotient algorithms.

## Search scope and remaining uncertainty

We read the closest primary papers at the cited sections, followed their radical, torsor, cubical, factor-chain and Frobenius-splitting connections, and searched ePrint/arXiv-indexed material for radical isogenies, square-root/sublinear evaluation, subgroup traces, chosen-root transport and composite Frobenius splitting. Search results were used to find papers; the comparisons above rest on the primary texts. The papers checked include the 2026 Decru updates. The published theta-group discussion in [6, §6.2.3] also refers to then-unpublished formulas, so unpublished work is a concrete remaining priority risk.

The conclusion is that the stated concrete improvements appear distinguishable from the inspected prior work. A public timestamp and reproducible material help others assess that conclusion; neither substitutes for expert review or proves the absence of an earlier result.

## Reproducibility and implementation scope

The [reproduction package](REPRODUCE.md) checks the branch and reductions with direct formulas, division fibers and independently reconstructed rational dual maps. It contains no implementation or benchmark of the general high-dimensional splitting subroutine. The factored evaluator accepts prime fields of characteristic at least 5. The single-block evaluator also accepts characteristic 3. The general-field statements rely on the proofs; the archive includes separate characteristic-3 normalization checks. The finite-field bit bound includes point counting and integer preprocessing. Its polynomial factors can be large and do not imply a practical speed-up at cryptographic parameter sizes.

## Primary references

1. Castryck, Decru and Vercauteren, *Radical isogenies*, ASIACRYPT 2020, ePrint 2020/1108. §5.1 and Lemma 8. [Paper](https://opencryptology.org/2020/1108).
2. Decru, *Getting to the right root: radical isogenies of every degree*, ePrint 2026/2595. Theorem 3.1, Propositions 3.2 and 3.11, §3.4 and §6. [Paper](https://opencryptology.org/2026/2595).
3. Decru, *Radical isogenies on every model*, ePrint 2026/2661. [Paper](https://opencryptology.org/2026/2661).
4. Bernstein, De Feo, Leroux and Smith, *Faster computation of isogenies of large prime degree*, ANTS XIV, 2020. [arXiv:2003.10118](https://arxiv.org/abs/2003.10118).
5. Robert, *The geometric interpretation of the Tate pairing and its applications*. Proposition 3.8, Theorem 5.5 and Remark 5.6. [Author-hosted paper](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/geometric_tate_pairing.pdf).
6. Robert, *Fast pairings via biextensions and cubical arithmetic*, ePrint 2024/517. Example 2.6 and §6.2.3. [Paper](https://opencryptology.org/2024/517).
7. Robert, *On the efficient representation of isogenies*, ePrint 2024/1071. Corollary 5.22, Propositions 6.4 and 6.11, Example 6.14. [Author-hosted paper](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/isogeny_survey.pdf).
8. Page and Robert, *Clapotis: Evaluating the isogeny class group action in polynomial time*. §6. [Author-hosted paper](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/group_action.pdf).
9. Bostan, Gaudry and Schost, *Linear recurrences with polynomial coefficients and application to integer factorization and Cartier–Manin operator*, SIAM J. Comput. 36 (2007), Lemma 13. [Paper](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf).
10. Galbraith, Gilchrist and Robert, *Improved algorithms for ascending isogeny volcanoes, and applications*. Corollary 3.4 and §4. [Author-hosted paper](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/climbing_volcanoes.pdf).
