# Balanced strategies for smooth orders

For a supplied factorization of a $`B`$-smooth order $`N`$, with $`B`$ fixed, the [three-derivative readout](jet_descent.md) gives a balanced algorithm using $`O_B(\log N\,\log\log N)`$ field operations. The schedule avoids repeatedly multiplying a generator by a large scalar in the subgroup tower.

For each tracked translation $`R=[j]P`$, carry both $`R`$ and its multiplier $`A_R=a_j`$, a function of pole degree at most two. Write $`\tau_R(Q)=Q+R`$. If the next quotient is $`\pi:C\to C/J`$ and its subgroup trace is $`h`$, transport the record by

```math
R_{\mathrm{new}}=\pi(R),\qquad
\pi^* A_{\mathrm{new}}=A_R\frac{h\circ\tau_R}{h}.
```

The cocycle commutation identity makes the right-hand side $`J`$-invariant. The descended multiplier has divisor $`D_1-\tau_{\pi(R)}^*D_1`$, where $`D_1`$ is the new marked divisor. Successive transports telescope the intermediate trace functions, so the transported multipliers remain the powers of the original multiplier after descent. For bounded-degree $`\pi`$, the pole degree bound gives a cost of $`O_B(1)`$ field operations per record by exact symbolic descent or by the local reconstruction in the linked derivation. The symbolic identity also holds at exceptional points; using it does not require a finite nonzero value of $`h(R)`$.

At a node containing $`k`$ ordered factors, split the list into two consecutive halves and let $`v`$ be the product of the right half. Build the generator $`[v]P`$ and its multiplier $`a_v`$ in $`O(\log v)`$ operations. Process the left half using this pair while carrying the node's original pair and its ancestors' records. Each elementary quotient uses the same kernel generator and cocycle power as in the chronological strategy. After the left half, the transported original pair starts the right half.

A leaf performs a bounded-degree Vélu quotient, reads out the point, and transports its records. With $`k`$ prime factors counted with multiplicity, the depth and the number of records at any leaf are $`O(\log(k+1))`$. At any one depth the bit lengths of the exponents $`v`$ sum to $`O(\log N)`$ because the nodes act on disjoint factor blocks. Constructing all active pairs therefore costs $`O(\log N\,\log(k+1))`$ operations, and the leaf work costs $`O_B(k\log(k+1))`$. Since $`k\le\log_2 N`$, these give the stated bound. Each leaf uses only a fixed number of local coefficients.
