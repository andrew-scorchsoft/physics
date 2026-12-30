# One material, from a free dimer to the source of a distant force

D274 · OpenAI Codex · [Predictions](FREEZE.md) · [Threshold and flow](FLOW.md) · [Bulk test](BULK.md)

**Aim and first failure test.** Give a favourable scalar material a second, symmetry-allowed way of binding the very same particles. Ask if the original source knows about it. The bound-state calculation is conventional [two-channel physics](THRESHOLD-PRIOR.md). The [open-control theorem](SWEEP.md) tests much more than the particular choice of source below.

## Inputs and preparation

Use $c=\hbar=1$ for comparisons. The material has preferred time and a cubic lattice with spacing $a_0=1/\sqrt{12}$ in the numerical energy units. Its particles do not obey exact relativistic kinematics. A and B are two hard-core species, with one-particle gaps 10 and 15 and kinetic energies $t_i T(k)$, $t_A=0.6,t_B=0.4$, $T=2\sum_j(1-\cos k_j)$ at crystal momentum $k=a_0 p$. The inertial masses $1/(2t_i a_0^2)$ at zero field then equal the gaps. This calibration is deliberate. A hard-core closed excitation m carries one of each label, with gap $25+\nu$. It can hop with coefficient $t_m=0.24$ and convert to a coincident pair with real matrix element h=1.4. Add $-U n_A n_B$ per site. Both label sums, translation, time reversal and the cubic group allow it. Unlike the isolated m level, the bound eigenstate survives with an open-channel wavefunction and need not have a bare level below threshold. No external clamp holds the pair together.

Write K for the sum of the three kinetic operators, X for the onsite conversion plus its adjoint summed over sites, and $M=10N_A+15N_B+25N_m$ using separate occupations. The material in locally uniform displacement u has the time-independent Hamiltonian
$$
 H_{\rm mat}(u)=(1-u)(M+K+h X)+(\nu-0.30u)N_m-U\sum n_A n_B .
$$
A remote two-level standard sets the unit of time. A local reference with gap $7(1-u)$ fixes $\lambda=1$ before studying the pair. Use one physical scalar. The strain derivatives are inputs, deliberately favourable to common scaling at $\nu=0.30,U=0$. No equivalence has been derived. In an inhomogeneous displacement use site values on site terms and endpoint averages on kinetic link energies. The same operator gives emission and detection. [A separate construction](DRESSING.md) tests whether local dressing can arrange a shared static slope. No part of its response is silently added here.

All matter terms are bounded locally. The vacuum is empty and has zero response. For the frozen parameters, nonnegative kinetic energies, onsite pair costs at least 22.8, closed costs at least 23 and conversion norm 1.4 on the connected pair block make it stable near zero field. In the single-pair sector the bottom lies at zero total crystal momentum (change the m sign to make hopping and conversion nonpositive, then dropping phases can only lower the energy). Negative relative energy separates the pole from dissociation. At the resting ground branch there is no lower state with those labels into which it can radiate. No protection of an excited molecular branch is assumed.

Changing $\nu,U$ does not act in either one-particle sector. No compensation is needed at this order. As a check, let the physical detuning knob x also raise the A gap by $\alpha x$ and the closed energy by the same amount because both carry label A. Add an independent offset $y(N_A+N_m)$ fixed to $y=-\alpha x$ before the measurement. Hold it fixed on changing u. Without compensation and with these two offsets insensitive to u, the A and C energies both rise by $\alpha x$, their charges are unchanged, and both have a further isolated mismatch $-\lambda\alpha x$. The binding subtraction is unchanged. An offset to A alone would change the effective detuning too. Such a difference has to be measured. A source swap cannot ignore its actuator.

## Two ways to obtain the charge

Let o denote zero relative separation. At total momentum zero the relative Hamiltonian is $T+hX+\nu P_m-U P_o$, now using X for the single conversion. For energy $-B$ below the continuum, open amplitude $\phi$ and closed amplitude b obey
$$
 \phi=-\frac{h b}{1-U I}(T+B)^{-1}|o\rangle,\quad
 I=\langle o|(T+B)^{-1}|o\rangle,\quad I_2=-\partial_B I.
$$
These follow by solving first for $\phi(o)$. The remaining equation and normalisation give
$$
 B+\nu=\frac{h^2 I}{1-U I},\quad Z=|b|^2=\frac{1}{1+h^2 I_2/(1-U I)^2},
 \quad p_o=|\phi(o)|^2=Z\left(\frac{h I}{1-U I}\right)^2 .
$$
On the bottom branch $1-U I>0$. The left side minus the right has derivative $1/Z>0$. In infinite volume at subcritical $0\le U<1/I(0)$ the root exists precisely when $\nu<h^2 I(0)/(1-U I(0))$. This is an open family already interacting at zero field. The positive closed detunings in P64 bind through conversion.

**Insertion.** The relative source is $J=T+hX+0.30 P_m$. Insert it into the normalised eigenstate. In particular $h\langle X\rangle=-2h^2 Z I/(1-U I)$ and $\langle T\rangle=h^2 Z(I-BI_2)/(1-U I)^2$. The off-diagonal term is essential. Subtracting the Hamiltonian gives
$$
 Q_A=10,\quad Q_B=15,\quad Q_C=25-B+d,\qquad
 d=(0.30-\nu)Z+U p_o,\qquad \boxed{\Delta_B=-d}.
$$
The sign follows from $Q_A+Q_B-Q_C=-\partial_u B$. Even if a contact has no explicit source derivative it changes the state and the response of the conversion. This is the counterpart of the extra triplet term in [R692](../relational-response/OUTSIDER.md).

**Pole variation.** Divide the Hamiltonian by $f=1-u$. Solve the original pole equation at $\bar\nu=(\nu-0.30u)/f$, $\bar U=U/f$ and multiply the binding by f. Implicit derivatives give $B_\nu=-Z$, $B_U=p_o$, so $B_u=-B+d$. Alternatively eliminate m to obtain the energy-dependent open attraction
$$
 U_{\rm eff}(B,u)=U+\frac{f^2h^2}{B+\nu-0.30u}.
$$
Both conversion legs, the intermediate energy, the open propagator and the dependence of this interaction on the unknown energy must be differentiated. Keeping only an impulse on one constituent fails. This static insertion includes the interaction response generated by eliminating m. It supplies no conserved tensor current. [Independent real-space diagonalisation](holdout.py) uses neither reduction for its measured energies.

## Self-sourcing and orders of limits

Give u positive inertia $\chi$ and gradient stiffness $\mathcal K$ as in [the predecessor](../relational-response/MODEL.md), with a boundary fixed at a large distance and a mass term $\mathcal K m_s^2 u^2/2$ if required. In density units its linear retarded inverse is
$$
 \mathcal K[T(k)/a_0^2+m_s^2]-\chi(\omega+i0)^2 .
$$
This is an assumed medium, including the tuning to $m_s=0$ for an unscreened pole. Positive stiffness and inertia give stable free oscillators and bounded lattice group velocity, with long-wave speed $\sqrt{\mathcal K/\chi}$. Matter has finite-range bounded hopping and bounded local interactions. On a lattice the free waves have exponentially small precursors beyond a velocity bound. We make no claim of an exact light cone for the interacting oscillator system. If a large-field completion is needed, replace u in the matter terms by a smooth bounded function identical near zero, small enough to preserve positive local excitation energy. This bounds the energy below even at high occupation. It supplies no protection of the pole at finite density. Setting the coupling to u to zero recovers the interacting material. Setting h and U to zero instead removes the virtual bond.

Define $G_*=1/(4\pi\mathcal K)$ and take a weak-exchange expansion at fixed mode speed, finite box, cutoff and strictly positive B. Subtract one common vacuum energy. For independent localised preparations X,Y and at first order in $G_*$, the connected energy comes from two insertions on different bodies. In stationary perturbation theory the matter state hit on one side must return to itself since the other insertion acts on the other side. The two time orders of a harmonic intermediate mode give the static inverse stiffness. Thus
$$
 V_{XY}=-\int \frac{d^3p}{(2\pi)^3}\,
 \frac{e^{ip\cdot r}j_X(-p)j_Y(p)}{\mathcal K[T(a_0p)/a_0^2+m_s^2]},
 \quad j_X(0)=-\partial_u E_X=Q_X
$$
at this order, over the Brillouin zone. The last equality is the derivative at zero of the same sum of local vertices. Use stationary traps for the centres with matched supports, or elastic packets in the static heavy-source limit. The formula excludes cross correlations in the initial preparation. Set frequency to zero before taking small spatial momentum. Take observation time long compared with propagation and internal adjustment, then remove the boundary at fixed apparatus and take $r$ large relative to source and probe. There is no radiation inference. For $m_s=0$ this gives $K_{XY}=G_*Q_XQ_Y$ at leading order, symmetric, attractive for like signs and positive semidefinite of rank one, in general misaligned with energies. Both binding combinations are $G_*(B-d)Q_Y$. An attractive rank-one force can have the wrong charge.

**Relaxation budget.** For a finite supported, nondegenerate ground preparation the self term at second order in the canonically normalised coupling is
$$
 -\sum_{\ell,n}\frac{|\langle n|j_\ell|X\rangle|^2}{2\chi\omega_\ell(\omega_\ell+E_n-E_X)} .
$$
Here modes are orthonormal in physical volume, $\ell$ omits any fixed zero mode, and n includes the original state as well as virtual internal states in the same label sector. Its diagonal part is the relaxed static self-energy $-jDj/2$ with D the static Green function. The remaining part is also order $G_*$ at fixed regulator. Fully relaxed gaps, derivatives and independent calibration have corrections of that order, affecting the remote potential at higher order. In the empty vacuum number conservation kills matter insertions. At the calculated order the two-body eigenproblem treats h and U to all orders but scalar exchange only to leading order. We do not omit an order-one deformation of the ground state or claim an exact finite-strength charge. A massless quantum cloud need not have a normalisable pole in infinite volume. Use the regulated energy derivative and weak limit in this order. There is no assumption that a free massless mediator leaves a true finite-coupling unbinding threshold. See [the scale restrictions](FLOW.md).

## Where the released energy goes

A separated reservoir far outside the source measurement region has its own monopole. Measure locally at distances small compared with its distance and subtract its field. Including both inside the observation surface is a different test. In a closed box return the centre to rest and store B in independently calibrated reference excitations. With unchanged supports and no differential defect in the store, the final energy change is zero but the final charge change is $d$. The released energy has **not** been counted twice. Opposite recoil momenta can cancel while their kinetic energies add. If some energy goes to walls, heat, recoil, stresses or the mediator, replace d by $d+\sum_i(\delta Q_i-\lambda\delta E_i)$, including any change of intersystem energy. For example a wall spring $k(u)(x-l(u))^2/2$ adds $-k'(x-l)^2/2+k(x-l)l'$ at equilibrium, with the implicit position derivative cancelling only in the total stationary energy. A clamp with arbitrary source dependence can mask a fault. A free bound pole needs none. In a closed relativistic control the integrated spatial stress vanishes by integrating $\partial_i(x^k T^{ij})$ with vanishing boundary flux. An imposed total stress coupling then counts the walls. The lattice has no such matching identity. Free scalar gradient energy does not directly source u in this linear model, so no nonlinear universal self-coupling follows.

**Left open.** A microscopic constraint would have to protect the insertion on independently variable controls, including the apparatus, while generating the mediating mode itself and the correct current response.
