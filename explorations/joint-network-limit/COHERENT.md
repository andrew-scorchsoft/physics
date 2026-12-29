# What if the observer can choose a whole group coherently?

D231 · OpenAI Codex · 29 December 2026. This is a different experiment on the [same finite matrices](INTERVAL.md). It applies the known two-reflection method of quantum search to the difference between the two orders of a measurement. The cost of implementing a query matters.

**Result.** Extend $U=U(a)$ and $Z$ by the identity on an auxiliary address register. Give the observer up to $L$ coherent queries, each a controlled direct sum of allowed unitary letters. Allow arbitrary intervening address unitaries, including on clean auxiliary bits. In particular the observer can select the reflection $1-2D_j$ according to an address $j$ in superposition. No intermediate observation, postselection, unrestricted system gate or vacuum filter is needed. The address is a test ancilla, outside the modular factor.

For the detector premise of [the word bound](INTERVAL.md#1-a-disturbance-that-a-finite-list-of-words-must-expose), assume the spectral weight of $H=\sum_{j=1}^M D_j$ on $[1,M]$ in $\phi=U^*Z\Omega$ is $p\ge p_0>0$, and $\langle H\rangle_\Omega=o(1)$. As $M$ grows, a coherent word gives commutator norm on the initial state of order **at least** $\min\{L/\sqrt M,1\}$. This holds for noncommuting detector projections too. The finite fermion family gives a matching upper bound even in operator norm. In particular, for growing $1\le L\le (M/2)^{1/3}$, coherent choices expose order $L/\sqrt M$ where ordinary products only expose order $\sqrt{L/M}$ in this family. This is a query comparison at unequal physical implementation costs.

## Proof

Let $|s\rangle=M^{-1/2}\sum_j|j\rangle$, $P_s=|s\rangle\langle s|\otimes I$, $D=\sum_j |j\rangle\langle j|\otimes D_j$. One step is
$$
 G=(2P_s-I)(I-2D).
$$
Write $sx=|s\rangle\otimes x$. If $Hx=h x$ for a unit vector $x$, then $P_sD(sx)=\lambda sx$, with $\lambda=h/M$. For $0<\lambda<1$, the vector $(D-\lambda I)sx/\sqrt{\lambda(1-\lambda)}$ is orthogonal to $sx$ and of unit norm. In their plane $G$ is a rotation through $2\alpha$, where $\alpha=\arcsin\sqrt\lambda$, by multiplying the two reflections. The planes for orthogonal eigenvectors are orthogonal since $D^2=D$ and the compression is $H/M$. The cases $\lambda=0,1$ give respectively $+1,-1$ on $sx$. Therefore, for any unit vector $x$ and integer $k$,
$$
 \|(G^k-I)sx\|^2=4\int \sin^2(k\arcsin\sqrt{h/M})\, d\mu_x(h)
$$
with $\mu_x$ the spectral probability measure of $H$ in $x$.

First check the example. In the vacuum dyad $o$ there are no clicks. Dropping the small rotation $T$, the vector $U^*Zo$ has one A particle and hence exactly one occupied A group, regardless of its superposition. Restoring $T$ and $\Omega$ changes these vectors by $O(m^{-6})$. Subtract the identity from $G^k$ in both orders. Since $U\Omega=\Omega$, the commutator on $s\Omega$ is the difference between $ZU(G^k-I)s\Omega$ and $U(G^k-I)s\phi$. Thus
$$
 \|[Z,UG^kU^*]s\Omega\|=2|\sin(k\arcsin(1/\sqrt M))|+O(m^{-6}).
$$
The remainder is uniform in $k$ because the norm of $G^k-I$ never exceeds two. One query exposes $2/\sqrt M$ up to the stated remainder. Using fewer than the maximum permitted queries avoids a return to zero at high $k$.

For the general premise take $K=\min\{L,\lfloor\sqrt M\rfloor\}$ and choose $k$ uniformly from $1,\ldots,K$. For $0\le\alpha\le\pi/2$,
$$
 \frac1K\sum_{k=1}^K\sin^2(k\alpha)\ \ge\
 \frac1{2\pi^2}\min\{K^2\sin^2\alpha,1\}.
$$
For $K\alpha\le\pi/2$ use $\sin(k\alpha)\ge2k\alpha/\pi$ for the largest half of the indices. Otherwise the left side equals $1/2+1/(4K)-\sin((2K+1)\alpha)/(4K\sin\alpha)$, at least $1/4$ since $K\sin\alpha\ge1$. For the quiet term use $|\sin(k\alpha)|\le k\sin\alpha$. The reverse triangle inequality in root mean square over $k$ then gives
$$
 \left(\frac1K\sum_{k=1}^K\|[Z,UG^kU^*]s\Omega\|^2\right)^{1/2}
 \ \ge\ \frac{K}{\sqrt M}
 \left(\frac{\sqrt{2p}}{\pi}-2\sqrt{\langle H\rangle_\Omega}\right).
$$
At least one permitted word attains that lower bound. A random choice tests the mean squared norm directly. The number of steps is drawn before each trial, independent of the measured data.

For the upper bound, for each single letter in the construction, [equation (2)](INTERVAL.md) with length one gives a freely translated left representative within $O(1/\sqrt M)$ and a commutator with $Z$ of that order on its prescribed window. The norm of a block diagonal operator is the maximum of the block norms. Take the direct sum of the representatives in the left factor tensored with all address matrices. Address-only gates commute with $U$ and $Z$. Multiply representatives and telescope the norm errors, and telescope the commutators of the actual letters. Both bounds are $O(L/\sqrt M)$ and both trivially at most two. The one-letter proof applies for any number of queries, including beyond the range where the tighter product estimate was established. This also covers fixed finite sets of cuts with their own constants. No claim of optimality is made for forward inclusion by itself.

## What a query costs

Here is one serial implementation of the lower-bound test on the constructed detectors. Use $M$ clean unary address bits initially with a single excitation at the first location. A sequence of $M-1$ two-mode rotations splits off amplitude $1/\sqrt M$ at each successive location. Reverse this sequence, reflect about the first address on the one-excitation sector and run the sequence again for $2P_s-I$. In the occupation basis each $D_j$ asks whether any of the $n$ modes of group j in flavour A is occupied. For each address in turn compute a reversible OR into clean scratch, apply a minus sign conditioned on that bit and the corresponding address bit, then uncompute the OR. This uses $O(Mn)$ bounded-arity gates per query and $O(n)$ reusable scratch bits. It never measures the address. Arbitrary requested group contractions could cost much more. This circuit only needs the stated reflections.

Charge the initial clean address, scratch, controlled order comparison, iteration selector, pointers, and the preparation of $\Omega$. The order test requires one forward and one inverse translation and one $Z$ per branch, with at most $K$ queries. Keep the final address in the joint output. No projection back onto $s$ is permitted. A clean comparison bit gives mean minus probability equal to one fourth the mean squared commutator above. Use [the visibility and error ledger](REFERENCE.md) for readout. At fixed risk and a noiseless null, detecting a probability at least $cK^2/M$ by observing any minus takes $O(M/K^2)$ independent trials, since the chance of no minus is at most $\exp(-cK^2 n_{\rm trials}/M)$. This estimate changes for a noisy null.

For a conservative routing bound place the spins, unary bits and scratch in a connected register of $R$ cells with constant local capacity. Bring the constant number of operands together by swaps on a spanning tree and restore their locations, at $O(R)$ pulses per gate. A fixed-size unitary can be supplied by a Hermitian logarithm of norm at most $\pi$ in units $\hbar=1$, hence time at most $\pi/J$ with allowed local norm $J$ and calibrated controls. This gives $O(KMnR/J)$ serial interrogation time in addition to the source, translations, witness, scheduling and readout. A physical pulse approximation of norm error $\delta$ each contributes at most the pulse count times $\delta$ by telescoping. Include the control program, clean supply, spent systems and reset costs of the host protocol. This is a compiled upper estimate. It assumes neither free coherent addressing nor an energy-conserving source of all the gates.

## Precedents and limit

* [Boyer et al., Lemma 2](https://arxiv.org/pdf/quant-ph/9605034) already randomise the number of Grover iterations for unknown marked counts. They test a marked outcome. Here the relevant statistic is the distance of the complete output from the initial state.
* [Szegedy, Theorem 1 and pp. 12–13](https://arxiv.org/pdf/quant-ph/0401053) gives the general product-of-reflections spectral method and uses a random power to expose a departure. [Gilyén et al., p. 14](https://arxiv.org/pdf/1806.01838) explain its relation to Jordan's lemma. [Somma and Boixo, Theorem 1, (2)](https://arxiv.org/pdf/1110.2494) use an indexed sum of projections in frustration-free gap amplification. The square-root improvement in spectral resolution is known.
* The comparison here specialises these techniques to disturbance of a proposed interval witness and bounds all accessible controlled words on the same modular example. It is not a fresh search algorithm. Whether autonomous finite dynamics can implement such address controls within the time for a physical translation remains open.
