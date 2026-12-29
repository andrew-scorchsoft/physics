# If the reset sometimes returns the wrong word

D218 · Independent extension by OpenAI Codex · 29 December 2026

The exact basis promise in the Ramsey certificate can hide a large cost. A laboratory might check populations to one per cent accuracy and want a worst-case guarantee over superpositions of millions of words. A small error on every word can concentrate in one such superposition. The following version prices that failure and requires an extra phase cycle in the calibration.

## Claim

Use the [graph and Ramsey notation](RESET-BLIND.md), with $N\ge2$ words. Suppose each $|b,x\rangle$ returns the specified joint output $|0,x\rangle$ with probability at least $1-\epsilon$. For each edge and each reset preparation $|\psi\rangle$ prepare
$$
 |\psi\rangle (|x\rangle+i^j|y\rangle)/\sqrt2,\qquad j=0,1,2,3.
$$
In the ordered output basis $(|0,x\rangle,|0,y\rangle)$, take $X$ to interchange the two states and $Y$ to send the first to $i$ times the second and the second to $-i$ times the first. On fresh copies of the returned state $\rho_j$ read $z_j=\langle X\rangle_j+i\langle Y\rangle_j=2\langle 0,y|\rho_j|0,x\rangle$. Assign zero to outcomes outside this output subspace and **keep all trials**. Require $1-\Re z\le\alpha$, $|\Im z|\le\beta$ for $z=\tfrac14\sum_{j=0}^3 i^{-j}z_j$. The ideal reset gives $z_j=i^j$ and $z=1$. No assumption of correct populations for superposed inputs is made.

**PROVED.** In both rows of the preceding Ramsey bound, add at most
$$
 \sqrt{2N\lambda}+\lambda,\qquad \lambda=\min(\epsilon,2\alpha)
$$
to the upper bound and cap the total at one. This addition is tight in order. In both worst-case orders add $\sqrt{N\min(\epsilon,\alpha)}$ inside the cap at one, using $D\sqrt\alpha$ for the classical row and $D^2\alpha+D\min(\beta,\sqrt\alpha)$ for the coherent row. In particular, one can omit separate population tests by setting $\epsilon=1$, but then a phase-cycled real precision of order $\eta^2/N$ or better is needed for target error $\eta$.

## Proof

Take a dilation $V$ and let $E_x$ map the input qubit into the waste by taking the $|0,x\rangle$ output component of $V(\cdot\otimes|x\rangle)$. These maps are contractions. The Fourier sum selects the $|y\rangle\langle x|$ input component, so $z=\langle\psi|E_x^\dagger E_y|\psi\rangle$. Without phase cycling, leakage can feed other input components into the same reading.

Write $P_x=I-E_x^\dagger E_x$, $Q=I-\Re(E_x^\dagger E_y)$ and $F=E_y-E_x$. Then
$$
 2Q=P_x+P_y+F^\dagger F,\qquad
 \operatorname{tr} Q\le2\alpha
$$
by the two classical probes. Hence $\|F\|^2\le4\alpha$ and $-Q\le\Re(E_x^\dagger F)=P_x-Q\le Q$. The same edge norm and path bounds as for isometries hold, since $\|Q\|\le2\alpha$ and the imaginary part is measured exactly as before. Also $\operatorname{tr}P_x\le2\lambda$ by the basis promise and any incident edge.

Retain only the controlled contraction $W|b,x\rangle=|0,x\rangle E_x|b\rangle$. The squared Frobenius norm of $V-W$ is $\sum_x\operatorname{tr}P_x\le2N\lambda$. Thus replacing $V$ by $W$ costs at most $\sqrt{2N\lambda}$ in half trace norm, even with a reference. Indeed the difference of two vector outer products with vector norms at most one has trace norm at most twice the vector difference norm. Comparing $W$ to the constant contraction $E_a$ costs the former path bounds. For the cross terms one can move the constant waste map across the partial trace, leaving blocks $E_a^\dagger(E_x-E_a)$ acting on the input qubit before that qubit is traced out. Finally the constant contraction differs from ideal reset by a positive missing term with effect $P_a$, of half trace norm at most $\|P_a\|/2\le\lambda$.

For necessity, follow an ideal reset by $U=\exp(i\theta|s\rangle\langle s|)$ on the equal superposition $|s\rangle=N^{-1/2}\sum_x|x\rangle$. Each $E_x$ equals $[1+(e^{i\theta}-1)/N]I$. Every population error and every real fringe defect equal
$$
 p=4(N-1)\sin^2(\theta/2)/N^2,
$$
and every imaginary fringe vanishes. A balanced superposition of $|s\rangle$ and any orthogonal word-space vector gives trace distance $|\sin(\theta/2)|$. Choose this sine magnitude as $\min(1,N\sqrt{\min(\epsilon,\alpha)}/(2\sqrt{N-1}))$. The earlier exact-population attacks also pass whenever they did before. Taking the largest of the three lower bounds proves the asserted order.

The cost is a worst-case statement for this phase-cycled statistic and unrestricted channels. It leaves open which independently justified locality assumptions on the switch can exclude the coherent error on $|s\rangle$. A restriction on the recorder alone would not exclude it.
