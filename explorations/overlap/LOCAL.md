# What one virtual transition per interaction can do

D278 · OpenAI Codex · 30 December 2026

**Use.** An analogue simulator designer could estimate the interaction energy from the excitation probabilities of a single kind of mediator. How badly can overlaps spoil that calibration, even if the matter gap closes? A claim about such a device fails as a universal law if an independent contact or the mediator's own clock is allowed. Start with the fully relaxed quantum state at a specified field configuration. Applying the result to the complete energy requires a separate field calculation.

## An engineered benchmark

**PROVED.** Exact first derivatives at zero applied field alone do not require a growing interaction range. On a chain take any nearest-neighbour terms $h_i$ with $\|h_i\|\le J$. Give each site a selector qubit and each edge a pointer, all with penalty $\Lambda |1\rangle\langle1|$ for fixed $\Lambda>0$. Define a circuit U. First take all selectors from zero to plus by Hadamards. Then on edge i, conditional on selector values 01 from left to right, rotate its pointer about Y by the operator angle $\arcsin(4h_i/D)$ for $D>4J$. Apply the even and odd layers in either order. Adjacent conditions exclude each other. The unitary uses only one edge at a time. Write P for the initial all-zero ancilla embedding. Then
$$
 P^\dagger U^\dagger D X_i U P=h_i .
$$
Indeed all other conditional rotations commute with this one and with the pointer readout. The active probability is $1/4$, and a rotation through angle a gives X expectation $\sin a$. This is a coherent local version of randomly selecting compatible observables. Compare [McNulty, Maciejewski and Oszmaniec, (4)](https://arxiv.org/pdf/2206.08912) on noisy local Pauli marginals and [Mitra, Ghosh and Mandayam, p. 3](https://arxiv.org/pdf/2011.11364) on commuting extensions.

Take $U(\sum h_i+\Lambda\sum n_{\rm anc})U^\dagger-\sum_i u_iD X_i$. Every conjugated term stays in its bounded circuit neighbourhood with unchanged norm. At zero field the exact ground energy is the matter ground energy and the cost to put any one ancilla in the excited sector is $\Lambda$ at fixed logical matter level. The full encoded band need not lie below all other levels, a distinction important for [analogue simulation, Def. 20](https://arxiv.org/pdf/1701.05182). Projection of the uniform field derivative on the code gives $-\sum h_i$, even at degeneracy. The circuit puts each energy in twice, once in the dynamics and once in the angle. It supplies no protection of an extra term, and the source can couple outside the code. Even in the empty case $h_i=0$ each pointer contributes $(\Lambda-\sqrt{\Lambda^2+4D^2u_i^2})/2$. With a bare massless gradient energy alone this negative curvature destabilises the empty bulk. This is only a control.

## A detuning with no energy lookup

Let matter have any finite Hilbert space in a fixed preparation sector. Attach a two-state mediator to each interaction i, with $n_i=|1\rangle\langle1|$, $X_i=|1\rangle\langle0|+|0\rangle\langle1|$. Use arbitrary Hermitian matter contractions $R_i$ and
$$
 H=\sum_i(\Delta_i n_i-g_i R_i X_i),\qquad
 \Delta_i>0,\quad g_i\ge0,\quad t_i=g_i/\Delta_i,\quad \delta=\max_i t_i .
$$
A sign can go in $R_i$. The matter has no other bare energy in this lemma. A single fractional change $\Delta_i\to(1+u)\Delta_i$ reads only the mediator population. Write $E=-F$ for the ground energy, $p_i=\langle n_i\rangle$, $K_i=\Delta_i p_i$ and $K=\sum K_i$. Thus $Q=-\partial_u E=-K$ at zero when differentiable. At a crossing use the appropriate extremal derivative in the ground space. With no active coupling, $F=K=0$. A nonzero $g_i R_i$ gives $F>0$ by a trial state in its two-level block with other mediators in zero.

Join two indices if their $R_i$ do not commute. Let d bound the degree, $\rho\ge1$ bound either ratio of adjacent detunings, and b bound $\|[R_i,R_j]\|$ there. Use $b=2$ in general or $b=1/2$ for projectors (write each as half the identity plus half a reflection).

**PROVED for every ground vector.** No length, matter gap, controller count or local matter dimension appears in
$$
 0\le F-K\le C K,\quad
 C=\left[2+bd(\sqrt\rho+1/\sqrt\rho)+4d(\rho-1)\right]\delta^2
       +2d^2(\rho-1)^2\delta^4 .
$$
The fractional error relative to F is at most $C/(1+C)$ for $F>0$. For equal gaps and projectors $C=(2+d)\delta^2$. This is a relative guarantee for one negative energy against zero. Subtract two different preparations by adding the absolute bounds. Without a lower bound on their energy difference one cannot divide by that difference.

### Proof

For a normalised ground vector $\psi$, write $\psi_a$ for its components at flag i and $H_{\bar i}$ for the Hamiltonian omitting that flag and its terms. Then $Y_i=H_{\bar i}-E\ge0$ by the trial restriction to flag zero. The occupied equation is
$$
 (\Delta_i+Y_i)\psi_1=g_iR_i\psi_0 .
$$
In particular $\sqrt{p_i}\le t_i$. Put $V=\sum g_i\langle R_i X_i\rangle=F+K$. Multiplying by the occupied bra and summing gives
$$
 F-K=V-2K=2\sum_i\langle\psi_1,Y_i\psi_1\rangle\ge0 .
$$
Similarly the two-occupied equation and $H_{\overline{ij}}-E\ge0$ imply
$$
 \|\psi_{11}\|\le\frac{g_i\sqrt{p_j}+g_j\sqrt{p_i}}{\Delta_i+\Delta_j}
 \le\delta(\sqrt{p_i}+\sqrt{p_j}).
$$

Write $S=\sum_i\Delta_i t_i^2\langle R_i^2\rangle$, $N=\sum_i\Delta_i t_i^2\|R_i\psi_1\|^2$ and $L=\sum_i L_i$ with $L_i=\Delta_i\|\psi_1-t_iR_i\psi_0\|^2$. Expansion gives $S-F=N+L$, and $N\le\delta^2 K$. Take the ground expectation of the commutator of H with $\sum_i t_i R_i D_i$, where $D_i=|1\rangle\langle0|-|0\rangle\langle1|$. Since $[n,D]=X$ and $[X,D]=2(1-2n)$,
$$
 V=2S-4N+\sum_{i<j}T_{ij},\qquad
 T_{ij}=t_i t_j\langle [R_i,R_j](\Delta_i X_iD_j-\Delta_j X_jD_i)\rangle .
$$
Consequently $F-K=2N-2L-\sum T_{ij}$. Only noncommuting edges contribute.

* Exchange of 01 and 10 gives magnitude at most $2b\delta^2(\Delta_i+\Delta_j)\sqrt{p_i p_j}\le b\delta^2(\sqrt\rho+1/\sqrt\rho)(K_i+K_j)$.
* Exchange of 00 and 11 cancels for equal gaps. Otherwise its contribution in magnitude is at most $2|\Delta_i-\Delta_j|t_i t_j\|\psi_{11}\|(\|R_i\psi_{00}\|+\|R_j\psi_{00}\|)$. Here $t_i\|R_i\psi_{00}\|\le\sqrt{p_i}+\sqrt{L_i/\Delta_i}$ by the triangle inequality, and likewise for j. Use the two-occupied bound above, $|\Delta_i-\Delta_j|\le(\rho-1)\min(\Delta_i,\Delta_j)$ and $(\sqrt x+\sqrt y)^2\le2(x+y)$. The result is at most $4(\rho-1)\delta^2[K_i+K_j+\sqrt{(K_i+K_j)(L_i+L_j)}]$.

Summing uses $\sum_{\rm edges}\sqrt{(K_i+K_j)(L_i+L_j)}\le d\sqrt{KL}$. Maximising $4d(\rho-1)\delta^2\sqrt{KL}-2L$ over $L\ge0$ gives the fourth-order term in C. This completes the proof.

**Cost and sharp order.** For one active projector, $F=(\sqrt{\Delta^2+4g^2}-\Delta)/2$ and $K/F=1/\sqrt{1+4t^2}$. Thus $(F-K)/K=\sqrt{1+4t^2}-1=2t^2+O(t^4)$. The leading coefficient for commuting channels is sharp. Disjoint copies give extensive absolute error. To keep a nominal binding scale $J=g^2/\Delta$ fixed, $t^2=J/\Delta$. A small fractional tolerance $\epsilon$ therefore costs order $J/\epsilon$ in detuning and order $J/\sqrt\epsilon$ in coupling in the equal-gap bounded-degree family containing the one-bond test at this calibration. The bare mediator detuning is finite at fixed tolerance. No isolated full many-body band is assumed or proved.

## Where the mixed correction enters

For two projectors A and B and equal $\Delta$, replace each coupling by $\eta g_i$ for a fixed-cluster expansion. Put $M=g_1^2A+g_2^2B$. Eliminating nonzero flags at energy $E=O(\eta^2)$ gives, on the 00 component,
$$
 \left[-\frac{\eta^2 M}{\Delta}
 -\frac{\eta^4g_1^2g_2^2}{2\Delta^3}(ABA+BAB+ABAB+BABA)\right]v
 =E\left(1+\frac{\eta^2 M}{\Delta^2}\right)v+O(\eta^6)\|v\|.
$$
The two-flip denominator is $E-\Delta$. The four-flip walks avoiding 00 internally go through 11 with denominators $-\Delta,-2\Delta,-\Delta$ at leading order. The remaining resolvent expansion converges for sufficiently small $\eta$ on this fixed cluster by the gap at $\eta=0$ and only even walks return. Conjugating the left side by the inverse square root of the right-hand weight gives the effective operator
$$
 -\frac{\eta^2 M}{\Delta}
 +\frac{\eta^4}{\Delta^3}\big(g_1^4A+g_2^4B+g_1^2g_2^2W\big)+O(\eta^6),
 \qquad
 W=AB+BA-ABA-BAB+\tfrac12[A,B]^\dagger[A,B].
$$
W vanishes for commuting projectors. For equal nonzero couplings on a two-dimensional block with rank-one projectors having overlap $0<c<1$, the top eigenvector of $A+B$ has eigenvalue $1+c$. Using $ABA=c^2 A$, $BAB=c^2B$ and $[A,B]^\dagger[A,B]=c^2(1-c^2)I$ gives $\langle W\rangle=(c+c^2/2)(1-c^2)$. This includes genuine overlapping links, for instance $(1+Z_1Z_2)/2,(1+X_2X_3)/2$, which reduce to such blocks with $c=1/\sqrt2$. On a simple leading branch (or identical copies), the fourth-order energy enters $F-K$ twice because its detuning exponent is $-3$ instead of $-1$. Equivalently, the exact fixed-cluster energy is $\Delta f(\eta/\Delta)$ with $g_i$ fixed, and the simple rescaled branch is analytic in $(\eta/\Delta)^2$. The uniform estimate above does not use the expansion.

[Bravyi and collaborators, Theorem 1](https://arxiv.org/pdf/0803.2686) give bounded-strength gadgets with extensive ground-energy error, and [Bravyi, DiVincenzo and Loss, Theorem 3](https://arxiv.org/pdf/1105.0675) bound the energy error of a local Schrieffer–Wolff truncation. The inequality here compares an exact energy to an expectation in its own ground state. A uniform energy remainder alone cannot simply be differentiated to obtain it.

**Limit.** The field shifts all mediator detunings by the same fraction as an input. This architecture requires all the relevant matter energy to come from mediated transitions. A direct allowed sector offset shifts the energy without changing the populations. Even the empty mediator excitation costs $+\Delta_i$ with charge $-\Delta_i$. The estimate therefore leaves protection of the permitted energy channels and their clocks open.
