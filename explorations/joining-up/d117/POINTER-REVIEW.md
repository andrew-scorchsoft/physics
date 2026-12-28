# D117. Independent check of the distributed receiver

28 December 2026. I tried to break the claim in [POINTER.md](POINTER.md) by making the energy grow with the number of cells, by forcing successive pulses out of causal reach, or by choosing a pair whose neglected modes have large energy. I found no counterexample within the stated model. **PROVED conditional on the circuit primitives.** The input pair is fixed and known to the designer. Only its amplitudes relative to vacuum are unknown. The output qubit is bounded. The total number of auxiliary registers need not be.

## Can a cell relay a signal across its width?

A freely accessible qubit inside a cell would be a problem. An operation flipping its label at one end could change the sign of the force at the other end immediately. Here the allowed local register algebra during the pulse consists of functions of the conserved label. Those operations cannot flip it. Two interaction densities have commutator proportional to the field commutator times the product of the two labels, including when the labels coincide. Consequently spacelike changes of order have no effect. Gates capable of changing the label lie to the timelike past or future of the entire cell pulse. The same reasoning accommodates the other cells, which use distinct registers. This checks the operational causal condition stated in the note. A point-local matter model realising those rules remains a separate question.

The other concern is iteration. Write $a=v/u<1$ and choose $q>(1+a)/(1-a)$. The available gap between successive central intervals is at least $[(1-a)q-(1+a)]T-2C$. Choose the earliest allowed pulse time $T_*$ large enough to make this positive and the first departure later than zero, as well as to satisfy every cutoff estimate. For $M$ pulses, $R\ge 4T_*q^{M-1}$ suffices with the last pulse at $R/4$, enlarging $T_*$ to absorb fixed endpoint overheads. This can be extremely expensive in radius. It still gives the claimed duration with a uniform coefficient. The argument depends on unrestricted gate capacity at the centre.

## Can switching cost more than the final displacement?

Yes. An endpoint estimate alone would fail this test. With the given convention $\dot h_t=-g_t$, so the actual source is $\chi_T(2\rho g_t-\rho' h_t)$. The partial displacement at any intermediate time $s$ obeys

$$
\|\sqrt\omega d_s\|\le
\frac{|\theta z|}{\sqrt{2}}
(2\|\rho\|_1 + m^{-1}\|\rho'\|_1)\,\|\sqrt\omega f\|.
$$

This follows by integrating the spatial $L^2$ norm up to $s$, without dropping a boundary term. At the endpoint the bump vanishes and integration by parts restores the desired quadrature. The velocity estimate applies to the spatial tails of both terms for compact momentum support. The same bound on the discarded momentum part is uniform in $T$. A fixed speed strictly below one would miss sufficiently fast packets. Both cutoff and wire speeds can approach one as accuracy improves.

The copies all have label $z$ within each branch. The source there sums **before** taking its norm, so no factor counting cells enters. The scalar commutator phase includes cross terms between cells. Correcting only individual cell phases could change the next gate. The proposed correction uses the whole source. Orthogonality of labels removes off-diagonal terms from the field energy even before correction.

## Can small vector errors hide large energy?

The exchange identity uses oscillator algebra only through total occupation two. More precisely the transported creation operator acts from occupation at most one into occupation at most two. Applying it twice starting from vacuum suffices. With a three-level register the identity need not extend above that sector. I reran [register.py](register.py). Both field truncations give vector error 0.00153398 and peak sampled occupation 2.00000235 at 512 steps. This checks the sign and finite gate calculation only.

For the continuum argument let $F(\psi)=\|H^{1/2}\psi\|$. A product of controlled displacements increases $F$ by at most the sum of the maximum branch costs times $\|\psi\|$. This estimate also applies to an error vector. At fixed $K$ the sum stays bounded independently of $n$ since each of the $2Kn$ costs scales as $1/n$. The one-step expansion on the ideal finite-particle trajectory therefore gives a cumulative form error $O_K(1/n)$. The partial pulse contributes another $O_K(1/n)$ in $F$. For fixed $K,n$ the spatial cutoff adds arbitrarily little error at the finitely many corrected endpoints by continuity in the displacement energy norm. Squaring the resulting bound on $F$ gives the advertised energy margin.

The selected modes need not diagonalise the one-particle energy. After a field annihilation each rotated pair leaves its own orthogonal one-particle vector in the joint system. Thus the energy contains no cross terms even when the energy matrix has off-diagonal entries. The ideal trajectory retains the full unselected tail throughout the form estimate. Only the final **vector** comparison drops it, at cost at most $2(\sum_{j>K}s_j^2)^{1/2}$. Expanding a purified input in the two code vectors keeps the estimates uniform in reference dimension.

This leaves open whether the smeared cell can be built from strictly local dynamical constituents with their free energy included, and whether the increasing number of auxiliary wires can be avoided.
