# The cost of a finite actuator

D276 · OpenAI Codex · [Budget fixed first](BUDGET.md) · [Sharp proofs](BLIND-SOURCE.md) · [Independent attack](REVIEW-SOURCE.md) · [Reproduction](flags.py)

**Decision.** A local spin can both respond to a field and change a bond. In the positive, independent family below, allowing arbitrarily many such spins cannot beat one at a fixed total vertex budget. Instability is a further price for a linear actuator. Rotation removes that price and leaves a finite error. [A different nonlinear law](SYMMETRY.md) defeats a generalisation to arbitrary controllers.

## Put the dial inside

Supply one site Hilbert space with vacuum, one label of each of two distinct hard-core species (gaps 4 and 6), and a two-label space with basis o (coincident) and m (converted molecule). The two labels can also occupy different sites. At zero hopping all separated states cost 10 relative to the common background. The pair has the same base cost plus V of [BUDGET](BUDGET.md). A negative local eigenvalue below **every** separated state is a real bound state in the atomic limit, with centre degeneracy. It is immobile. Work in fixed occupied cells, or fix the centre sector before differentiating. The [mobile network](BRIDGE.md) tests a different extension. The reference gap is $1-u$ measured against an independent remote standard.

For an n-by-n dial use two local registers $k,l=0,\dots,n-1$, $w=1+k/(n-1)$ and $h=(1+l/(n-1))/2$. They commute with the closed Hamiltonian. They select contact and conversion independently. This is a set of preparations of a single time-independent system. Neither w nor h is identified with the applied field. The controller includes a quantum spin that can change state, even in one register sector. The two conserved numbers alone have no such dynamics. Use degenerate memories with zero idle energy. Preparing a codeword from a known blank is a reversible permutation in that manifold, with zero ideal net work. For instance a bounded generator of norm $\pi/\tau$ swaps two states in time $\tau$ (use $\pi(I-S)/(2\tau)$ for swap S). This prices an external preparation, not a clock inside the material. The dials require $2\lceil\log_2 n\rceil$ binary slots, coefficient resolution of order $1/n$ and, if resetting an unknown uniform word isothermally, at least $2 k_B T\log n$ of ideal erasure work. No finite device realises an open continuum. At 256 values each there are 16 bits. All endpoint bounds already hold with two values each. Refining the grid changes the memory and fabrication precision, not the reference or microscopic field normalisation. Changing a setting in an occupied cell costs its energy change including the relaxed spin. Preparing different sectors is not a free continuous knob. Cross-talk, the selector law and the ability to prepare and read the registers are supplied.

Use a canonical scalar with unit kinetic coefficient, positive Dirichlet lattice Laplacian L, stiffness 64 and bare mass squared $m_0^2$. On site add the terms
$$
 (1-u)M+V\Big(1-\sum_i a_i X_i\Big)
 +\sum_i\{D_i(1-Z_i)-g_i u X_i\}.
$$
M counts the base gaps, including 10 on m. V vanishes off the pair. All spins are present even when empty. Start with one $a=1$. We also relax the resource constraint to any finite bank with $D_i\ge3$, $a_i,g_i\ge0$, $\sum a_i\le1$, $\sum g_i\le8$. The last sum is the **operator norm** of the bare source on these spins since the X's commute and their signs can be aligned. Gaps, weights, count and bare mass can vary across designs, never with a tested setting. Site density is one. Arbitrarily large gaps add spectral bandwidth, not extra source budget. The rotating alternative changes just the last sum as in [the proof](BLIND-SOURCE.md).

**Try to break it first.** A term $-\eta I$ on the pair space alone (zero on singletons) shifts the entire binding by $+\eta$ with no slope change. It is a matched extra contact and molecular detuning, allowed by label conservation, reality and lattice symmetry. The pure open contact also breaks the successful nonlinear variant at first order. Such terms must be forbidden or controlled by any claimed protection.

For the lower channel $v=-b$, one linear spin has diagonals $-b,2D-b$ and off-diagonal $ab-gu$ after subtracting M's contribution. The pole E obeys
$$
 E=-b+\frac{(ab-gu)^2}{E+b-2D}.
$$
The retained norm fraction is $[1+(ab-gu)^2/(E+b-2D)^2]^{-1}$. This multiplies the partial derivative of the right hand side when computing the slope. At zero field the extra binding is $R-D$, $R=\sqrt{D^2+a^2b^2}$. Spin excitation costs $D(1-D/R)$ and the cross term contributes $-a^2 b^2/R$ in the normalised state. Their sum is $D-R$. The empty energy cancels once from the matched sectors. Direct diagonalisation and the pole agree. For a bank the contributions add because all flags see the same V eigenvalue. With $S,T$ defined in [the proof](BLIND-SOURCE.md),
$$
 B=bT,\quad Q_s=10,\quad Q_c=10-bS,\quad
 \Delta_B=b(S-T),\quad |\Delta_B|/B=|S/T-1|.
$$
In particular the absolute error can be small in the middle of a sweep even when a corner fails. The [polynomial obstruction](PENCIL.md) is a second check. At fixed h, entries on the occupied block are affine in w. The fixed flag source cannot track the nonconstant level on a whole interval by simply including the internal spin in the Hilbert space. The generic finite-register direct sum need not be such an affine family on a fixed space.

## Sharp answers for the supplied budget

**PROVED in the bank class.** The calibrated ratio decreases with b. Jensen and Cauchy–Schwarz in [the detailed proof](BLIND-SOURCE.md) give the following attainable lower bounds for the worst fractional error on the full rectangle. They also apply to the exact finite-grid test. The original rotation with $a=1$ is more restrictive.

| Architecture | Worst error, minimum | Attaining case |
|---|---:|---|
| Linear, stable empty origin | 32.8761% | $a=1,D\simeq3.62922,g\simeq3.81010,m_0^2=4$ |
| Rigid empty rotation, $a=1$ | 5.8676% | $D\simeq6.84277,g=8$, [fixed gate check](REVIEW-SOURCE.md) |
| Rigid empty rotation, positive banks allowed | 3.3833% | $a\simeq0.405745,D=3,g=8$ |

NUMERICAL endpoint readings below use one separated charge 10 throughout, $\lambda=1$. In the second design the sign of the defect changes.

| Design | w, h | B | Bound charge | Absolute defect | Relative defect |
|---|---|---:|---:|---:|---:|
| Linear optimum | 1, 0.5 | 1.402589 | 8.797501 | 0.200090 | 14.266% |
| Linear optimum | 2, 1 | 3.143854 | 7.889724 | 1.033578 | 32.876% |
| Rotation bank optimum | 1, 0.5 | 1.246824 | 8.710991 | 0.042184 | 3.383% |
| Rotation bank optimum | 2, 1 | 2.570086 | 7.516869 | 0.086955 | 3.383% |

A shorter non-sharp check illustrates the scaling. Write $f_i=a_i/R_i$, $G=\sum g_i$. Jensen gives $-S'=b\sum g_i f_i^3\ge b S^3/G^2$. For a worst error $e<1$, $S\ge1-e$ and $T$ increases. Integration implies
$$
 (1-e)^{-2}-(1+e)^{-2}\ge (b_1^2-b_0^2)/G^2 .
$$
Indeed $S_1^{-2}-S_0^{-2}\le T_0^{-2}[(1-e)^{-2}-(1+e)^{-2}]$. For the original single full flag taking $D\to\infty$ at fixed g instead makes $S\to0$. Maintaining its slope requires $g\sim D$, costing unbounded norm and, for a linear flag, unbounded compensating curvature.

## Which field survives?

Use classical field coordinates with the exact conditional quantum ground energy and relax the field. This is a Hamiltonian model on classical phase space and normalised quantum states with energy given by the field energy plus the state expectation. The scalar feels minus that expectation's derivative and the states obey Schrödinger evolution. Their energy derivatives cancel. This choice supports a static calculation and small fluctuations, not an exact quantum-field claim.

In the original DRESSING empty cell $D=g=\Delta/2$. Its energy is $D(1-\sqrt{1+u^2})$, with curvature $-D$. In general the clamped spin has zero second derivative for the linear vertex, versus relaxed $-g^2/D$. For a simple ground state, differentiating the eigenvector equation on its orthogonal complement gives
$$
 E''=\langle H''\rangle-2\sum_{n>0}|H'_{n0}|^2/(E_n-E_0).
$$
For the rotation $H''(0)=g^2 Z/D$, which cancels the same virtual term in vacuum. This direct term changes no first derivative. More generally relaxing a variable with positive Hessian C and mixed block F subtracts $FC^{-1}F^T$ from the clamped Hessian by completing the square. For a constrained zero direction project only after checking no drive in it. No positivity is being asserted for excited energies, differences or a branch crossing.

For the **empty linear** bank $C_v=\sum g_i^2/D_i$. The quadratic inverse at the empty origin is $64L+(m_0^2-C_v)I$. The square-root inequality in [the proof](BLIND-SOURCE.md) proves global stability at or above threshold. Below it a homogeneous bulk at $m_0^2>0$ has two minima $\pm u_*$, where $m_0^2=\sum_i g_i^2/\sqrt{D_i^2+g_i^2u_*^2}$. The right side strictly decreases for positive u if any vertex is nonzero. The curvature there is $\sum g_i^4u_*^2/(D_i^2+g_i^2u_*^2)^{3/2}>0$. A positive gradient cost favours uniform minima in free bulk. These are displaced materials outside the prescribed reference test. With no mass and a nonzero linear vertex the empty uniform energy runs down without bound. Rotation instead leaves $64L+m_0^2 I$ in vacuum. A pinned boundary or a positive mass fixes the uniform mode.

For identical independent copies per cell, curvatures add exactly. If their density is $\rho$ per unit cell in a uniform effective medium the zero-mode subtraction is $\rho C_v$. A nonuniform array must instead use a diagonal local susceptibility in the real-space matrix. A finite number of defects changes a finite-rank block and may cause a local instability. It need not gap a bulk wave. Periodic or random dilution need not have the simple effective-medium dispersion. Returning to one copy per site write $\mu^2=m_0^2-C_v$ (linear) or $m_0^2$ (rotation). The static response near zero momentum is $[\mu^2+64|q|^2+O(|q|^4)]^{-1}$. The time-dependent linearised empty spin has a pole at $2D_i$. Its virtual contribution to the inverse is $-(g_i^2/D_i)/(1-(\omega+i0)^2/(4D_i^2))$ from the two spectral denominators. Thus inertia at small frequency is $1+\sum g_i^2/(4D_i^3)$ including the unit field kinetic term. The static reference residue is $1/64$ in momentum space. It has not been sent to zero by rescaling the field.

For small $\mu>0$ and $r\gg1$ in the continuum scaling limit, attenuation is $e^{-r\mu/8}$. A fractional loss below p requires $r\lesssim-8\log(1-p)/\mu$ before lattice and boundary errors. A linear medium with $\mu^2$ fixed has $C_v\le4-\mu^2$, so the first floor becomes $1-0.6712386861\sqrt{1-\mu^2/4}$ (coefficient rounded). At criticality a quartic term survives. The inverse Laplacian describes the infinitesimal response first. One cannot claim the same residue at unlimited distance from a fixed finite source.

## Occupied cells and exchange

For fixed preparations minimise the **whole** functional. In a box write $F=64L+m_0^2 I$. The equilibrium is $Fu_*=Q(u_*)$ using raw local energies, including all empty spins. The Hessian is $F+\operatorname{diag} E_j''(u_{*j})$. For a bound cell replace each linear flag's empty curvature by
$$
 -g_i^2D_i^2/[D_i^2+(a_i b-g_i u)^2]^{3/2}.
$$
It is never more negative than $-g_i^2/D_i$. Therefore in the stable regime with pinned boundary the energy is strictly convex, coercive and has one equilibrium for finitely many sources. The inverse of this real-space Hessian, not a momentum fit to an inhomogeneous sample, is the probe response.

For a rotated occupied flag put $R^2=D^2+a^2b^2-2Dab\sin(gu/D)$. Its contribution to energy is $D-R$ and curvature
$$
 -\frac{g^2ab}{DR}\sin(gu/D)+\frac{g^2a^2b^2}{R^3}\cos^2(gu/D).
$$
At the bank optimum with one occupied pair the negative part is bounded by $g^2ab/[D(D-ab)]<11$. The positive Dirichlet Green diagonal is below $1/64$ by [the lattice bound](SYMMETRY.md). Thus even a negative rank-one defect of size 11 leaves strict convexity (apply $u_x^2\le G_{xx} u^TG^{-1}u$). The same argument works for the full-gate optimum. The empty rotation adds no curvature. No general dense positive-matter vacuum is inferred.

[flags.py](flags.py) solves these stationary equations on sides 7 and 11 at the high corner, with massless empty Hessian. At side 11 the centre fields are 0.029536 and 0.028127, raw charge sums 11.76686 and 7.46722, and integrated net sources $\sum_x(Q_x-m_0^2u_x)$ of 7.84123 and 7.46722 respectively, with maximum stationarity residual below $10^{-10}$. They differ from the clamped-field readings. The latter source drives $64Lu$ and already subtracts the bare restoring force. A finite pinning box is essential for this comparison.

For small source perturbations about the empty equilibrium, introduce independent test strengths multiplying the **occupied minus empty** energies. This defines a mixed derivative, without changing the vacuum stiffness. A quadratic minimisation gives connected coefficient $-Q_X G_{XY}Q_Y$ with $G=(64L+\mu^2 I)^{-1}$, for disjoint sites. The same derivative appears actively and passively by reciprocity. For finite bodies the single-body relaxation changes this derivative. In a massless rotation medium the exterior field reads the actual local charges at equilibrium. Linearising one localised body's minimum in the distant field of the other gives the same product with those relaxed charges to first order in the off-diagonal Green entry. For an on-site pair this follows directly by varying $\tfrac12 u^TG^{-1}u$ on the two-site restriction at zero off-diagonal entry. For the critical linear medium a nonlinear bulk remains. These distinctions prevent a static calibration from being silently substituted into a strong-field force.

**Limits.** Hold settings and nonzero binding fixed, relax internal spins, take the static differential response in a finite pinned box, remove the boundary, then take small momentum or large separation. Large gaps and refined grids are separate tests. We take no unbinding limit. No family in either positive bank class can have vanishing worst fixed-background error, even granting unbounded gap, many spins and perfect static range. The engineered [nonlinear counterexample](SYMMETRY.md) uses further input. Whether a microscopic symmetry selects it remains open.
