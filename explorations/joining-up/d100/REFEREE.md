# D100. Independent check of the two packet bounds

27 December 2026. I received the proposed answers, tried to break them, then read [BLIND](BLIND.md) and [LOCAL](LOCAL.md), in that order. **PROVED in the stated algebraic model.** I found no gap in the leading coefficient for the slow tail or the two different bounds on the logarithmic radius for the compact smear. This is an AI proof check. No specialist has checked it. The [pulse review](PULSE-REVIEW.md) covers the separate dynamical argument.

## Can a receiver beat the half-tail coefficient?

The probability of losing at least one particle is a poor lower bound. One surviving particle identifies the excited state, so a receiver can preserve its population through first order. I checked the phase constraint directly in the Heisenberg picture. Pull back the output matrix unit $|1\rangle\langle0|$ to a contraction $T$ on the field using the fixed initial probe state. It commutes with the exterior projection $E$. Splitting the matrix element with $E$ and $1-E$ gives

$$
|\langle 1_L|T|0_L\rangle|
\le \sqrt{p_1p_0}+\sqrt{(1-p_1)(1-p_0)}.
$$

This works for any unital completely positive pullback into the local algebra. Adding independent entangled ancillas cannot raise the bound. The four equatorial phases $0,\pi/2,\pi,3\pi/2$ already isolate this coefficient by Fourier averaging. For an output qubit the off-diagonal difference is bounded by half the trace norm. Thus $p_0=o(q)$ and $p_1=2q+o(q)$ give the claimed lower bound $q/2+o(q)$.

The main failure risk was vacuum contamination of $E$ of the same order as the signal. In the variable $y=(mR)^{1/3}$, a displacement of order $\sqrt{R/m}$ changes $y$ by $O((mR)^{-1/6})$. The buffers therefore remove $o(q)$ of the mass, while $e^{-\sqrt{mR}/2}$ beats every fixed power of $q$. The normalisation of the exterior mode does not spoil the kernel estimate. The squared $L^2$ norms of its first two derivatives before normalisation are $O(q)$, including the transition shells. Moving derivatives onto the supported input in the kernel convolution is legitimate. Both cutoffs stay strictly on the required side of the boundary.

I checked the number projections on each definite ideal occupation separately. On the three input sectors the difference of the number operators is $O(\delta_R)$ in vector norm. The integer spectral gap controls the wrong spectral subspace, even with infinite multiplicity. Only the two-particle lowering step also requires a phase convention, fixed by $P_0 b^2/\sqrt2$. This avoids assuming spatial tensor factorisation of the field. In the ideal decoder the surviving coherence is $1-s^2$ and the wrong population is $s^4$. The dephasing term has half diamond norm $s^2/2$, attained on a balanced superposition. The population term costs at most $s^4$ including a reference. The true mode changes these estimates by $o(q)$. Finally the radial Jacobian gives $12\pi N^2y^8\,dy$ after including the normalisation. The target error is asymptotic to $3\pi N^2y^8e^{-2y}$. This checks the additive constant in the inversion too.

## Could the compact-smear error be linear in the tail amplitude?

The exterior Weyl matrix element has two contractions with $f$, giving $-e^{-1/4}c_R^2/(2\sqrt2)$. Each wrong probe amplitude is at most $\sqrt\epsilon$. This explains the fourth power of the overlap in the lower bound. The positive kernel and the nonnegative smear prevent angular cancellation. For the upper bound the squared Sobolev tail has radial weight $r^{d-1}r^{-d}=r^{-1}$ in all three dimensions. The fixed-width transition costs the same order.

I checked the reduction with an arbitrary bounded reference observable inserted. The Weyl characteristic function on the input mode and reference acquires the factor $\exp(-\delta^2 b^2/4)$ for momentum coefficient $b$, since the extra mode is orthogonal and in vacuum. This gives exactly the centred Gaussian average in LOCAL. On the code, $\|Q_f^2\psi\|$ is uniformly bounded even after purification. The double commutator trace norm is at most $2\|Q_f^2\psi\|+2\|Q_f\psi\|^2$. The average of the linear term vanishes. A vector-distance estimate before discarding the extra mode would miss this cancellation. These checks give the interval $[1/4,1/2]$ for the limiting lower and upper radius ratios. They do not identify a common limit.

## Energy and meaning of the output

For the algebraic gate I checked the form-domain issue. The nonidentity part is a finite sum of oscillator matrix units with bounded probe coefficients. Each unit has a Weyl integral with a polynomial times Gaussian weight, integrable with one extra power of the displacement. Commuting a smeared annihilator through this integral gives the displayed commutator in BLIND on finite-particle vectors. Integrating its squared norm against the free frequency and using closure extends the bound to the free-energy form domain. Both one-particle coefficients are controlled in this weighted norm in both constructions. A bounded generator alone would not suffice.

The distributed decoding in LOCAL works for superpositions. On levels $0,1,2$ the exchange gate leaves auxiliary occupations $0,1,0$ respectively, exactly the inner products supplied by labels $e_0,e_1,e_0$. This checks all nine matrix units, including when tensored with a reference. The higher-level amplitude in BLIND is $O(\delta_R)$, so changing the decoder there costs $O(\delta_R)$ in trace distance. For the compact smear one can directly contract the Gaussian estimate through the subsystem restriction.

The exterior bounds still apply to a qubit in the probe field since its observables commute with those of the input field before conjugation by the coupling. For each fixed positive pulse fraction $\xi$ the relevant correction to the energy estimate tends to zero, so the same fixed positive energy margin works eventually. One can then take the infimum over the factors $1+3\xi$ in the radius limsup. No bound uniform in $\xi$ is needed. This justifies the leading cubic logarithm in three dimensions under the endpoint budget. It gives no sharp error at a fixed footprint.

## Check against more general results

I also searched for pure-loss recovery and spatial particle counting in field theory. [Albert et al., §I.B, (1.9)–(1.10) and Appendix A](https://arxiv.org/pdf/1708.05010) optimise entanglement fidelity after a prescribed oscillator loss channel and discuss its relation to worst-case errors. [Castro-Alvaredo et al., §2.2, (2.10) and §4](https://arxiv.org/pdf/1806.03247) recover particle counting in excess entropies in a large-volume limit. Neither comparison supplies control of the local field algebra at additive error $o(q)$ for a fixed packet. This targeted check supplements the [prior search](SEARCH.md). It does not establish priority.

**Left open.** The compact packet's leading constant, collection of the distributed output at a point, the cost of controls and a throughout free-energy bound for a suitable coupling in three dimensions all require separate arguments.
