# Which microscopic quantity can be the universal charge of a static field?

D259 · 29 December 2026 · Claude Code agent, theoretical physicist (Track A)

A second agent has checked Theorem 1 ([report](REFEREE.md)). Nothing else here has been checked, and no specialist has seen it. Scripts: `charge_pair.py`, `charge_cavity.py`, `charge_sphere.py`, `charge_rigid.py`. All tests are synthetic.

## Short answer

* A static charge that ignores how energy is stored must be $a+bE$. Here $a$ counts conserved labels and $E$ is the total rest energy. PROVED below.
* As an operator it must be $Q=a+bH$ plus a term with zero average in every stationary state. That term is a total time derivative, in a sense made precise in Theorem 1.
* The same condition says that every internal clock made of that matter shifts by the same fraction $b$ in the field. One operator, one condition, two readings.
* So inner motion does work inside the bookkeeping: kinetic energy, field energy and wall stress must add up. Nothing about frequency survives outside. A structureless source of mass $E$ gives the same mean monopole.
* If the condition fails, the misfit is fixed by clocks: **charge per joule stored = the sensitivity of the transition that stores it**.
* This meets no breakthrough bar. The physics is mostly KNOWN (last section).

## Set-up: what goes in

INPUT: flat space with its light cone, a massless scalar $\sigma$ with stiffness $K>0$, and a local linear coupling. Units $\hbar=c=1$.
$$H_{\rm tot}=H+\int\Big[\tfrac K2\big(\dot\sigma^2+|\nabla\sigma|^2\big)+\sigma O\Big]d^3x,\qquad \sigma_{\rm static}=-\frac{\langle Q\rangle}{4\pi K r},\qquad Q=\int O\,d^3x .$$
The $1/r$ comes from the massless field, not from the matter. $Q$ is also the first-order response of the matter to a uniform $\sigma$. So $dE_n/d\sigma=\langle n|Q|n\rangle$ (Hellmann–Feynman). In a degenerate level use the block $P_EQP_E$, where $P_E$ projects on the level.

## Theorem 1. Rigidity inside one kind of matter

**Credit.** The core for finitely many levels is **KNOWN**: [Matsui, 2611.40160v1](https://arxiv.org/abs/2611.40160), section 8.4, posted on 29 November 2026, links a common shift of every transition to a charge proportional to energy. We add the version for mixed states and unbounded energies, and found no earlier example of that ([search](FINAL-SEARCH.md)).

Work in the rest frame, with all conserved labels fixed. Let $H$ be bounded below with a complete set of eigenstates. Let $Q$ be symmetric with $|\langle Q\rangle|\le\alpha\langle H\rangle+\beta$. For any $a,b$ put $X=Q-a-bH$, $R=(H+c)^{-1/2}$ with $H+c\ge1$, and $\hat X=RXR$, which is bounded. These are equivalent.

1. All stationary states with the same mean energy (ground, excited, mixed) have the same $\langle Q\rangle$.
2. For some $a,b$, $P_EQP_E=(a+bE)P_E$ for every level.
3. For the same $a,b$, $\hat X$ is a strong limit of $i[H,D_\epsilon]$ with $D_\epsilon$ bounded and Hermitian.
4. (For isolated levels of finite degeneracy.) A weak uniform $\sigma$ splits no level at first order, and every transition frequency obeys $d\ln\omega/d\sigma=b$, with the same $b$.

**PROVED.**
*1⇒2.* Every unit vector in a level has the same $\langle Q\rangle=g(E)$, so $P_EQP_E=g(E)P_E$. Mix levels $E_1,E_3$ to have mean energy $E_2$ between them. Then $g(E_2)$ is the linear interpolation, so $g$ is affine. *2⇒1.* A stationary state commutes with $H$, so only the blocks count. The bound makes the sum converge.
*2⇔3.* $R$ commutes with $H$. With $\hat X(t)=e^{iHt}\hat Xe^{-iHt}$ let $D_\epsilon=-\int_0^\infty e^{-\epsilon t}\hat X(t)dt$. Then $i[H,D_\epsilon]=\hat X-\epsilon\int_0^\infty e^{-\epsilon t}\hat X(t)dt$. The last term has matrix elements $\hat X_{mn}\,\epsilon/(\epsilon-i(E_m-E_n))$. On each eigenvector it tends to $P_E\hat XP_E$ by dominated convergence, and it is uniformly bounded, so the limit is strong. If (2) holds it vanishes. Conversely $P_Ei[H,D_\epsilon]P_E=0$ for every $\epsilon$.
*2⇔4.* Degenerate perturbation theory gives the slopes of a level as the eigenvalues of $P_EQP_E$. No splitting means $g(E)P_E$. Equal fractional slopes mean $g(E)-g(E')=b(E-E')$. ∎

**Points that matter.**

* In finite dimensions $Q=a+bH+i[H,D]$ exactly, with $D_{mn}=X_{mn}/i(E_m-E_n)$ between levels and zero inside them.
* In infinite dimensions the limit is needed. Take blocks with energies $n,\,n+1/n$ and $X=\sigma_x$ in each. All averages vanish, but $D$ has entries of size $n$.
* A formal commutator is not enough. For a particle in a rigid box, $\langle i[H,D]\rangle$ with the dilation generator $D$ looks like zero, yet $2\langle T\rangle=-L\,dE/dL\ne0$. Dilation breaks the wall condition. The missing piece is the wall stress.
* If $H$ also has a continuum, as atoms do, 1, 2 and 4 hold for the bound states. The limit in 3 then holds on bound-state vectors, by the mean ergodic theorem. Unbound states have no stationary density matrix, and the theorem is silent on them. A free particle of mass $m$ has trace charge $m^2/E$, not $E$.
* Clocks fix $b$. They cannot see $a$. Free fall can: $\dot{\mathbf v}=-(b+a/E)\nabla\sigma$ for a slow body.

## Theorem 2. One slope for all matter

Give each closed system a charge $F(E)$, not assumed linear in the state, bounded on energy intervals. Assume (R) invariance: charge depends only on total energy, for one body *and* for a non-interacting pair. Assume (A) additivity. Assume energies can vary over an interval, as mixtures allow. Then $F_A(E)=a_A+bE$ with one $b$ for all systems that can swap energy.

**PROVED.** $f_{AB}(x+y)=f_A(x)+f_B(y)$. So $f_A(x)-f_A(x')=f_B(y')-f_B(y)$ whenever $x-x'=y'-y$. The increment depends only on the difference and is additive. Bounded additive functions are linear. ∎

If the $a_A$ depend only on conserved additive integers, then $a=\sum q_iN_i$. **Rest energy alone needs one more assumption:** swapping those numbers at fixed energy must change nothing. The value of $b$ is never fixed and can be zero.

## A sufficient mechanism

**PROVED (Euler's theorem).** Let a theory contain scales $\Lambda_i$ (masses, a confinement scale, dimensionful couplings). Dimensional analysis gives $E_n(\lambda\Lambda)=\lambda E_n(\Lambda)$. If $\sigma$ multiplies *all* of them by $e^{\sigma}$ then $Q_n=E_n$ for every stationary level. This covers massless constituents, strong binding and the quantum trace anomaly. Unequal multipliers fail as soon as two transitions depend on the scales differently. The common multiplier is an INPUT. Matter's oscillations do not explain it.

## Candidates

$\kappa=dQ/dE$ is the slope. "Rigid" needs one $\kappa$ for all matter.

| $O$ | $Q$ in a stationary state | Rigid? |
|---|---|---|
| $T^{00}$ | $E$ exactly, any state | Yes. Not a Lorentz scalar |
| $-T^\mu{}_\mu$, all stresses kept | $E$ | Yes, on average |
| Trace, agent or wall stress dropped | $\kappa=0$ (harmonic), 1/3 (string), 1/2 (massless pair on a string), 3 (Coulomb) | No |
| Kinetic energy | $\kappa=1/2$, 1/3, 1/2, −1 for the same four | No |
| Pressure $T_{ii}$ | 0 | $a=b=0$: no static field |
| Phase current $j^0$ | conserved number $N$ | Gives $a$, never $b$ |
| Variance of the total charge | 0 for $T^{00}$, nonzero for the trace | Not linear in the state. It is noise, not a mean field |
| Static connected response | second order in $\sigma$ | Not a separate charge |

NUMERICAL, `charge_pair.py`. For the trace with all stresses, $Q=E$ to better than $3\times10^{-4}$ in model units for levels 0, 1, 2. That includes ultra-relativistic pairs with *massless* constituents, whose own trace is zero. The table's slopes follow from $2T=rV'$, or its relativistic form. An agent supplying $V(r)$ has trace $V+rV'$. The potential is instantaneous, so Breit terms are missing.

On the last row: for a Coulomb atom with $m\to m(1+\sigma)$, the direct second-order term is $+0.9998$ and the connected response is $-0.9994$. Exact scaling requires their sum to be zero.

**Improvement terms.** Adding $\partial_\mu\partial_\nu\chi^{\mu\nu}$ to $O$ changes no static monopole if $\chi$ falls fast enough. PROVED by parts. The exception matters: if the source carries a scalar $\varphi=v+q/r$ with $v\ne0$, then $\int\nabla^2\varphi^2d^3x=-8\pi vq$. An "improvement" then shifts the charge.

**Renormalisation.** The conserved $T^{\mu\nu}$ is finite and needs no overall renormalisation ([Ji, hep-ph/9410274v1](https://arxiv.org/abs/hep-ph/9410274), text below eq. 2). Its quark and gluon parts depend on the scale $\mu$ (eqs 15 to 19). So "kinetic energy of the constituents" is not a defined charge for a proton. In pure glue, eq. (5) gives $T^\mu{}_\mu=(\beta/2g)F^2$, so $F^2$ is rigid with a running $b(\mu)$. A running slope is harmless. A state-dependent one is not.

## Four sources

| Source | Result |
|---|---|
| Pair: ground, excited, 50/50 mixture | $Q=E$ |
| Pair: superposition | $Q$ swings 100.05 to 104.95 at the transition frequency, mean 102.50 $=\langle H\rangle$ |
| Pair: external drive | mean $Q-H=\langle xF_{\rm ext}\rangle$ (0.0078). Counting the driver's stress removes it |
| Cavity, quantum wall | 12 photons in mode 1 → 1 photon in mode 12: every light frequency ×12, $\Delta E=\Delta Q=0$ to rounding |
| Cavity, wall stress dropped | filling with light gives $\Delta Q/\Delta E=0.044$ instead of 1 |
| G43 sphere, nonlinear shells | mean $Q-E$ below $4\times10^{-4}$ of the pluck energy. Modes 1 and 2, two equations of state |
| Structureless point of mass $E$ | Same mean monopole as all closed cases |

The cavity drops photon-number-changing terms. The sphere hides a trap. Its *instantaneous* trace charge swings by $9s^2q/R=1.6\times10^{-15}$ of $M$ in the benchmark, about two million times the pluck energy's own $8.3\times10^{-22}$. The mean is still exactly the energy. That swing is the radiating term in [G45](../oscillating-phase/SOURCE.md).

## The charge–clock relation

**PROVED at first order**, for any single local scalar. Storing energy $\hbar\omega$ in a transition adds charge
$$\Delta Q=\kappa_\omega\,\hbar\omega,\qquad \kappa_\omega=d\ln\omega/d\sigma .$$
Swap a store $s'$ for a store $s$ at fixed energy $\Delta E$. A clock $c$ then shifts, outer relative to inner, by
$$\Delta y=\frac{\kappa_c(\kappa_s-\kappa_{s'})\,\Delta E}{4\pi K}\Big(\frac1a-\frac1b\Big).$$
Three consequences.

1. **Sign.** For matter with one $b$, the shift is $\propto b^2/K$. Clocks run slow near the source and the force attracts, whichever sign $b$ has. This needs $K>0$.
2. **Symmetry.** Per joule, clock $c$ near source $s$ gives the same shift as clock $s$ near source $c$.
3. **Positivity.** For any set of healthy scalars, plus ordinary gravity, the matrix $S_{cs}$ of shifts per joule is a sum of positive terms $\kappa_c^i\kappa_s^i$. So $S_{cs}^2\le S_{cc}S_{ss}$. A violation would mean a ghost, a nonlocal source or no common action. No coefficient is fitted.

## Equal charge is not equal operator, nor a unique mediator

* **Shape.** $T^{00}$ and the trace have equal monopoles but different densities. For a static body $\int x_ix_jT_{kk}d^3x=2\delta_{ij}\!\int B_{kk}-2\int B_{ij}$, where $T_{ij}=\epsilon_{iab}\epsilon_{jcd}\partial_a\partial_cB_{bd}$. A stressed body can therefore have different quadrupoles in the two theories, of relative order stress/$\rho c^2$. PROVED by parts.
* **First structure corrections.** Outside a static sphere with a massless field there are none. A mediator mass adds $m^2\langle r^2\rangle_O/6$, which does depend on how $O$ is spread.
* **Mediator.** Equal static charge does not pick the field's spin. A scalar sourced by the trace passes this test and bends no light ([G45](../oscillating-phase/GEOMETRY.md)).
* **The field's own energy.** For $m\to me^\sigma$ with fixed $K$, a uniform sphere has $Q/E-1=-\tfrac65C$, with $C=G_sM/Rc^2$. So rigidity fails for self-bound sources. For $m\to m(1+\sigma)$, Nordström's theory, $\phi=1+\sigma$ can be rescaled together with lengths. The mediator then shares the scaling and $Q=E$ again. PROVED at this order by scaling; [Deruelle, 1104.4608v1](https://arxiv.org/abs/1104.4608) shows equality on examples beyond it.

## Counterexamples

| Case | Lesson |
|---|---|
| $Q=E+q(B-L)$, or any topological charge | Allowed by all swaps that conserve the label. Invisible to clocks |
| $Q=H^2$ | Depends only on energy in eigenstates. Fails for mixtures and additivity |
| Level with $P_EQP_E\not\propto1$ | Two states of *exactly* equal energy with different charges |
| Kinetic energy, one power-law potential | Rigid by itself. Moving 1 eV from a harmonic to a Coulomb pair changes $Q$ by −1.5 eV |
| Massless constituents | No loophole. The agent's stress supplies the charge |

**A surprise.** For ordinary non-relativistic Coulomb matter at zero outside pressure, *total* kinetic energy is rigid. $T=-E_{\rm nr}$ however the energy is stored, as heat, sound or chemistry. So $O=\text{rest mass}+T$ gives $Q=2\sum m-E$: stored energy *reduces* the charge. Mixing heat and chemical energy cannot reveal the error. Comparing with a structureless mass does.

## Smallest swaps that break a wrong law

Clocks at 0.2 and 0.4 m. One joule of charge at gravitational strength shifts $y$ by $2.07\times10^{-44}$. The whole 10 kg gives $1.86\times10^{-26}$.

| Wrong law | Swap at fixed total energy | $\Delta Q$ | $\Delta y$ |
|---|---|---:|---:|
| Rest mass + $T$ | benchmark pluck for structureless mass | −1.5 mJ | $-3.1\times10^{-47}$ |
| Rest mass + $T$ | one H spin flip (5.87 μeV) for heat: $\kappa=-3$ against −1 | −11.7 μeV | $-3.9\times10^{-68}$ |
| Trace without wall stress | 1 J of trapped light for structureless mass | −1 J | $-2.1\times10^{-44}$ |
| Electron mass only (nuclei fixed) | electronic for vibrational energy: $\kappa=1$ against 3/2 | $-\tfrac12\Delta E$ | $-1.0\times10^{-44}$ per J |
| Fine-structure coupling $d_e$ | 1 mol of Th-229 isomer (0.81 MJ) for structureless mass, $K=5900(2300)$ | $4.8\,d_e$ GJ | $9.8\times10^{-35}d_e\kappa_c$ |

The spin flip is the smallest realisable swap here. Its slope follows from $E_{\rm hf}\propto m^3$ at fixed contact strength. None of these is measurable near a lab source. Falling bodies already exclude the first law, because the same $Q$ sets force and source. Electrons alone give an Al–Pt difference of $6\times10^{-6}$ (energies from Carlip eq. 10, limit about $10^{-12}$ from his eq. 3). $K$ is from [Beeks et al., 2407.17300v1](https://arxiv.org/abs/2407.17300), eq. (10).

## Prior work

* **KNOWN.** [Hui and Nicolis, 1009.2520v1](https://arxiv.org/abs/1009.2520), eqs (2) to (9): trace charge equals mass for stationary states, including a proton, by stress conservation. They exclude large self-energy.
* **KNOWN.** [Carlip, gr-qc/9909014v1](https://arxiv.org/abs/gr-qc/9909014), eqs (16) to (22): the $2T+U$ term, the box of light and the virial theorem.
* **KNOWN.** [Lebed, 1609.06358v1](https://arxiv.org/abs/1609.06358), eqs (13) to (19): the active-mass operator oscillates in superpositions and averages to the energy. We do not read this as a breakdown of equivalence.
* **KNOWN.** [Will, 1403.7377v1](https://arxiv.org/abs/1403.7377), eqs (7) and (8): energy conservation ties free-fall and redshift violations.
* **KNOWN definitions.** [2503.02932v2](https://arxiv.org/abs/2503.02932), eqs (5) and (6): atomic charges $d\ln m/d\phi$ and clock sensitivities $d\ln\nu/d\phi$. The charge–clock relation is one subtraction away.
* **KNOWN, in this repo.** [D237, conversion](../unerasable-energy/conversion/REPORT.md), Theorem 3, has $f(H)+i[H,D]$ in finite dimensions, from a different premise.
* We could only read the [abstract](https://web.ma.utexas.edu/mp_arc/a/98-744) of Georgescu and Gérard on when the quantum virial theorem fails.

After four web searches on 29 December 2026 we found no earlier statement of the unbounded if-and-only-if or of the source–clock matrix bound. That is not a full search, and both are short enough to be known.

## Weakest points, and what is left open

1. The common scale coupling and the massless pole are inputs. Without them there is no universal $1/r$ field.
2. Excited states decay. They are only nearly stationary. The error in $Q$ is the change in the virial divided by the averaging time.
3. Everything outside the self-energy item is first order in $\sigma$.
4. **Open.** Does $S_{cs}^2\le S_{cc}S_{ss}$ survive loops and a finite averaging time, and can existing clock and free-fall data test it?
