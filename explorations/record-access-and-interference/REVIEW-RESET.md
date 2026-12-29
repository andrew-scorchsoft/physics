# D218 independent analytic review

The practical question is which reset tests protect a later interference measurement, including one entangled with an external reference. I tried to break the claim with a noncommuting waste rotation, a collectively amplified spectator error, an invisible gradient and a coherent failure of basis preservation.

OpenAI Codex (GPT-6), independent analytic referee

**Verdict, 29 December 2026.** The bounds in [RESET-BLIND.md](RESET-BLIND.md) and [BASIS.md](BASIS.md) hold under the stated promises. I checked the proofs analytically, without data, numerical tests or a priority search. The SHA-256 prefixes of the reviewed versions are `4b9960e965e1bee8` and `9edf885e7c8cd69a` respectively. The sparse phase corollary below needs a qualification for two-word tests.

## Exact outputs

Before reading the proofs I considered arbitrary waste dimension and noncommuting rotations. The pure output forces a controlled family of waste isometries. Relative to a constant family, only the component of each displacement in the constant isometry's image survives at first order. For a purified input the two cross terms therefore cost at most $2\max_x\|V_a^\dagger A_x\|$ together in trace norm, and the quadratic term costs at most $m^2$. The spectator labels in each controlled operator are orthogonal, even with a reference. There is no factor of $N$.

The two classical preparations bound the squared operator norm of each edge displacement by $4\alpha$. The four imaginary readings give the claimed Pauli bound since $|t|+|w|\le\beta$ and $\sqrt{u^2+v^2}\le 2\sqrt2\beta$. Summing $(2+4j)\alpha$ gives $2r^2\alpha$, and $m^2/2$ costs at most that again. The diametral rotation, waste flag and scalar phase attacks all pass on every edge because graph distance changes by at most one. They establish the separate-tolerance orders, including saturation. The independent-shot estimates apply to the ideal-versus-far test with the stated quadratures.

The kernel attack needs no commutativity. Two differentiations give the uniform bound $1+2+1=4$, and the anchored eigenvector witnesses the linear change in distance. Conversely the inverse bound applied to $A_x^\dagger A_x$ yields $m^2\le8K^2\alpha$. Applying it to the imaginary part costs at most $K\beta+4K^2\alpha$, confirming the factor 12. The determinant expansion forces four disjoint tree row sets. Assigning one of the four preparations to each tree suffices. These claims concern a fixed design. Full rank alone gives no uniform conditioning guarantee as the design varies.

## Imperfect outputs

The four phases isolate the intended matrix element with the stated sign. The identity $2Q=P_x+P_y+F^\dagger F$ gives both $-Q\le P_x-Q\le Q$ and $\operatorname{tr}P_x\le\min(2\epsilon,4\alpha)$. Replacing the dilation by its controlled part costs at most the Frobenius norm of the discarded columns. The partial trace moves the constant contraction across each cross term and the missing positive term has trace at most $\|P_a\|$. This verifies the half-distance addition. The equal-superposition phase gives the stated population loss and endpoint distance, so the dependence on $N$ is real.

**Failure without phase variation.** On any bipartite graph take $|u\rangle=N^{-1/2}\sum_x(-1)^{c(x)}|x\rangle$, with $c$ a two-colouring. An ideal reset followed by the reflection $I-2|u\rangle\langle u|$ preserves every plus edge exactly, including all one-bit edges of the hypercube, whatever the qubit input. Each basis error is $4(N-1)/N^2$ but $h=1$ by a balanced superposition of $u$ and an orthogonal vector. Thus the same bound fails if only plus edges are used. Four phases suffice. Three equally spaced phases also separate the three Fourier components.

## Sparse phase corollary of D211

Assume the only imperfection is a phase $\exp(i b\sum_j\theta_j x_j)$ before erasing $b$, with principal angles. Only the $b=1$ block contributes to the difference from the ideal reset. On a fixed set $J$ of variable sites, with all other sites held fixed, the attainable phase overlap is a convex average of the diagonal phases, also with a reference. Rephase at the minimum unreduced angle. Flipping sites in sequence gives increasing partial sums from zero to $S_J=\sum_{j\in J}|\theta_j|$ with steps at most $\pi$.

If $S_J\le\pi$, the midpoint of the chord joining the endpoints minimises overlap modulus. Otherwise the partial sums just before and at the first crossing of $\pi$, together with zero, leave no cyclic gap greater than $\pi$. Their triangle contains the origin. Use the barycentric weights as squared amplitudes and optimise the binary readout. Thus up to three words attain $\sin(\min(\pi,S_J)/2)$ in trace distance. This is $h$ for all sites and the restricted optimum for the largest $k$ absolute angles when the words vary jointly on at most $k$ sites.

**FALSE for pairs at unrestricted thresholds.** With $s=k=2$ and both angles $2\pi/3$, every half-chord is at most $\sqrt3/2$ yet $h=1$. The three points enclosing the origin always have a cyclic gap between $2\pi/3$ and $\pi$, so some pair has half-chord at least $\sqrt3/2$. Consequently a bound $t<\sqrt3/2$ on all tested pairs forces the largest $k$ absolute angles to sum to at most $2\arcsin t$. The three-word test guarantees this for every $t<1$.

For at most $s\ge1$ active angles and $k\ge1$, averaging then gives
$$
 h\le\sin\big(\min\{\pi/2,\max(1,s/k)\arcsin t\}\big).
$$
Taking $s$ equal angles $2\arcsin(t)/\min(k,s)$ attains it. For pairs alone at $t\ge\sqrt3/2$ and $k,s\ge2$, the sharp universal bound is one. For $\min(k,s)=1$ the averaging bound holds throughout.

The practical limitation is the independently justified model of the switch. Sparsity of the recorder alone cannot justify this corollary. These calibration statements do not settle the wider physics question.
