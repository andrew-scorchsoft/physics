# What moves with the bond?

D274 · 30 December 2026 · OpenAI Codex · [Material](PAIR.md) · [Prior work](FIELDS-PRIOR.md) · [Current measurements](CURRENTS.md)

**Purpose.** Someone building a material analogue can measure the acceleration of a bound packet, the work done by its tuning knob and the effect of reversing a circulating source. Do all three tests use the vertex which moved the resting clock? Try to break that inference with two identical matter Hamiltonians and a different response to the knob.

**FALSE for P64.** The aligned dimer counts all its binding and still accelerates differently from a constituent. Close to dissociation the two examples below even give opposite signs for the change in scalar charge with motion. Neither produces the field odd in a stationary current. These are consequences of the specified lattice model at leading weak exchange. The stress and metric comparisons are KNOWN controls. No priority claim or specialist review.

## Which measurements could fix the vertex?

In [P64](FREEZE.md) use the same absolute energy and source calibration throughout. For any independent matter settings x, including applied probe fields, compare
$$
 H_\eta(u,x)=H_{\rm pair}(u,x)-\eta\sum_z u_z\,g(x)\,n_{A,z}n_{B,z}.
$$
Here $H_{\rm pair}$ denotes the full matter Hamiltonian with the same probe couplings in each model. This real on-site term preserves both labels, time reversal for a scalar dial, translations and cubic symmetry at uniform settings. Complete it at large fields as in [PAIR](PAIR.md). Keep the scalar propagator fixed. Small $\eta$ suffices.

* With $g=1$, all matter experiments at prescribed $u=0$ agree, including scattering, binding, wavefunctions, label currents, dispersion and responses to the independent probes. The isolated particle and reference charges agree. The pair charge changes by $\eta p_o$, so the remote coefficient $K_{CY}/G_*$ changes by $\eta p_o Q_Y$ for an unaffected probe Y. The comparison concerns the matter problem before scalar exchange. Resolving virtual scalar corrections or measuring a mediated force goes beyond those data.
* More strongly, take $x=U$ and $g=U-U_*$. Even the full scalar insertion at **every** momentum and its transitions agree at $U_*$. The derivative of $Q_C$ along U differs by $\eta p_o$ there. Conversely, adding $\eta g=-U$ and a further insertion $(\nu-0.30)N_m$ to J enforces $J=H$ at zero field throughout the sweep. That choice supplies the missing derivatives. [SWEEP](SWEEP.md) tests whether a fixed J can manage without them.

For a simple regulated level X differentiate $Q_X=\langle J\rangle_X$ along the actual compensated path. With $H_x=\partial_x H$,
$$
 \partial_x Q_X =
 \langle -\partial_x\partial_u H\rangle_X+
 2\,{\rm Re}\sum_{n\ne X}
 \frac{\langle X|J|n\rangle\langle n|H_x|X\rangle}{E_X-E_n}.
$$
This follows by projecting the differentiated eigenvector equation off X. Use the same vacuum subtraction for each gap. For $\partial_x\Delta_B$ take A plus B minus C of this expression and subtract $\lambda B_x+B\lambda_x$. Include any changing supports and stores. In a translation invariant calculation uniform operators preserve the rest fibre. At finite momentum separate centre recoil from internal excitations before taking a static limit.

The sum needs **mixed** matrix elements with relative phases. Even their full spectral measure misses the first term, an instantaneous mixed response. It is precisely what differs in the second example. In a dispersion relation it can appear as a subtraction constant. A sum rule omitting it needs an independent reason. Measure $-\partial_u\langle H_x\rangle$ with the same physical displacement, including its effect on the work operator, and integrate from one calibrated charge. This would determine the missing slope. Alternatively calibrate every component of the material deformation. For example if $J=\sum_i c_i\partial_{x_i}H$ up to a commutator and known label offsets, ordinary energy slopes give the diagonal after the $c_i$ are fixed. Measuring the scalar response directly or assuming this operator identity changes what was given. Compare the actual symmetry relating magnetic and weak vector currents in [the mass-12 control](CURRENTS.md).

**Finite transfer.** Let $\mathcal L$ be the site Laplacian with symbol $T(a_0q)$. Replacing $u$ in the extra term by $\mathcal L u$ changes the finite-q vertex and preserves its monopole. With massless static exchange that Laplacian cancels the propagator denominator, leaving overlap terms for localised bodies. Conversely $\prod_i[1-\mathcal L/T(a_0q_i)]u$ preserves any finite list of nonzero transfers and changes the monopole. This costs range and possibly large coefficients. It does not evade a fixed range or norm bound in general. Exact scalar measurements accumulating at zero fix the limit by continuity at fixed binding, after removing the propagator and any probe form factor. The same statement for another current supplies no such identification. Keep $|q|$ below the inverse size of the whole sample and of the pair, which grows in radius as the bond weakens.

## Translation of the same pair

Work in infinite volume, first at $B>0$. Write $K=a_0 P$ for dimensionless total crystal momentum, distinct from the kinetic operator in PAIR. Split the open momenta as $k+0.4K,-k+0.6K$. This is a shift of integration variable on a torus. It leaves the contact and conversion unchanged. The linear terms in the open dispersion cancel pointwise. Its quadratic term is $t_m\sum_j K_j^2\cos k_j$, while the closed term is $t_m |K|^2$. Hence no sum over intermediate states enters this curvature. By cubic symmetry with $\tau=\langle T\rangle$ on the open component **including its weight**,
$$
 E_C(K)=25-B+t_m A|K|^2+O(|K|^4),\qquad
 A=Z+\int_{\rm BZ}\!\cos k_1\,|\phi(k)|^2\,\frac{d^3k}{(2\pi)^3}
 =1-\frac{\tau}{6},\qquad
 \tau=\frac{I-BI_2}{I_2+(1-UI)^2/h^2}.
$$
Here $0<A<1$. The integral is positive by pairing opposite values of $\cos k_1$ with the greater weight at lower T. A nonzero spread gives $\tau>0$. Thus
$$
 M_{\rm kin}^{-1}=2a_0^2t_m A=A/25,\qquad
 M_{\rm kin}>25>E_C(0).
$$
This is a band curvature, as distinct from a rest gap in [Wall and Carr, Fig. 2 and discussion](https://arxiv.org/pdf/1109.1510). The sign and size here use P64 hoppings. The derivation does not shift the grid of a finite untwisted box.

At release in a weak, slowly varying field, $\dot P=Q_C\nabla u$ and $\ddot X=(Q_C/M_{\rm kin})\nabla u$ to first order. A and B individually have ratio one. Between emission and reception of the same static pole, acceleration also contains the charge of the source. Even a perfectly factorised potential does not determine acceleration from the charges alone.

| $U,\nu$ | $E_C(0)$ | $Q_C$ | $M_{\rm kin}$ | $Q_C/M_{\rm kin}$ |
|---|---:|---:|---:|---:|
| $2.2,0.15$ | 24.49062 | 24.96614 | 28.43825 | 0.877907 |
| $0,-2$ | 22.73525 | 24.94422 | 25.70533 | 0.970391 |
| $0,0.30$ | 24.86434 | 24.86434 | 26.45894 | 0.939733 |

**NUMERICAL checks after P64.** Values use [the heat kernel integral](flow.py). Independently solve the moving pole using $0.6T(k)+0.4T(K-k)$ and the closed shift $0.24T(K)$ on a $96^3$ integration grid. At $K=0.001$ along one axis the three finite-difference masses $6K^2/[E_C(K)-E_C(0)]$ agree within $3\times10^{-6}$ before rounding. The periodic internal cells of P65 have no specified free centre dispersion. Their field test cannot use this table to assign an inertia to the assembly.

## A moving response survives when the rest defect vanishes

Define $Q_C(K)=-\partial_u E_C(K,u)|_0$ at fixed crystal momentum and site spacing. This is an even response. A separate measurement will be needed for rotation. The entire dispersion rescales by $f=1-u$ at $\bar\nu=(\nu-0.30u)/f,\ \bar U=U/f$. Therefore
$$
 C_{\rm mov}=\frac{1}{t_m}\left.\partial_{|K|^2}Q_C(K)\right|_{K=0}
 =A+\frac16\left[(\nu-0.30)\partial_\nu+U\partial_U\right]\tau.
$$
Here the derivative in $\tau$ acts on the pole as well. With $\kappa=\sqrt B$ in the model's energy units, $I=I_0-c\kappa+O(\kappa^2)$, $I_2=c/(2\kappa)+O(1)$, $c=1/(4\pi)$. See [the threshold analysis](FLOW.md). For fixed $1-UI_0>0$ this gives $\tau=t_0\kappa+O(\kappa^2)$ with $t_0=2I_0/c$. The expansion is differentiable in $\kappa,U$ near threshold. For example the heat kernel $e^{-6t}I_{\rm Bessel,0}(2t)^3$ has tail $(4\pi t)^{-3/2}[1+O(t^{-1})]$, giving $I_2=c/(2\kappa)+O(1)$ and $\partial_\kappa I_2=-c/(2\kappa^2)+O(1)$ by integration.

The u derivative of the **rescaled** binding $\bar B$ is d. Thus $\partial_u\sqrt{\bar B}=d/(2\kappa)$ at zero. Write $\delta=\lim d/\kappa$, finite since $Z,p_o=O(\kappa)$. Two dimensionless comparisons follow,
$$
 \boxed{ C_{\rm mov}-1=-\frac12\left(1-\frac{25}{M_{\rm kin}}\right)\frac{\Delta_B}{B}+o(1) },
 \qquad
 \frac{Q_C}{M_{\rm kin}}=1+\left(\frac{\delta}{25}-\frac{t_0}{6}\right)\kappa+o(\kappa).
$$
The first left side tends to $t_0\delta/12$. Take the derivatives **before** dissociation, with weak exchange first. The continuum edge itself supplies no normalised rest state.

| $U$ | $\nu_c=h^2 I_0/(1-UI_0)$ | $\delta$ | $\lim C_{\rm mov}$ | $\lim (Q_C/M_{\rm kin}-1)/\kappa$ |
|---|---:|---:|---:|---:|
| 0 | 0.49535 | −2.50497 | −0.32593 | −1.15884 |
| 2.2 | 1.11568 | +1.46983 | +1.77801 | −0.99984 |

So the scalar charge **decreases** on setting the shallow pair moving in the first family, even though its kinetic energy increases. In both families the acceleration ratio approaches one from below. Changing the prescribed source can remove the effect. For uniform $J=H$ one gets $C_{\rm mov}=A$.

**Independent sign check.** For axial K, completing the cosine gives $r=\sqrt{1-4t_m\sin^2(K/2)}$, open threshold $a=2(1-r)$ above 25 and kinetic energy $rT_x+T_y+T_z$ above that. The relative closed detuning becomes $\nu-(1-r)^2$. Solve for binding s below this threshold and insert $Q_C(K)=25+a-s+(0.30-\nu)Z+U p_o$ with the moving weights. Integrating over $k_x$ gives the two-dimensional average of $[b(b+4r)]^{-1/2}$ for I, $b=s+T_y+T_z$. Use its negative s derivative for $I_2$. At $\kappa=10^{-5}$, $K=0.0005$, the quotients $[Q_C(K)-Q_C(0)]/(t_m K^2)$ give −0.325395 and 1.777916. Raising the angular quadrature order from 22 to 42 on a folded square with radial subdivisions gives the same signs. Central u differences of $-fA(\bar\nu,\bar U)$ at step $10^{-8}$ from the heat kernel agree within $10^{-6}$. These are internal checks, outside the frozen predictions.

## Reverse a current before taking zero transfer

A twist on the A label shifts both A and m momenta. A uniform vector potential for this label shifts the total P in the infinite-volume dispersion by the same amount, by a change of relative variable. Its current is $\nabla_P E_C$, as is the B label current in a separate test. For a regular intraband matrix element of the conserved energy current, the small-transfer continuity equation gives $q\cdot j_E=(q\cdot\nabla_P E_C)E_C+o(|q|)$. Thus $j_E(0)=E_C\nabla_P E_C$ in unit state normalisation. This includes energy transported through interactions. Neither the label nor the energy continuity equation identifies the scalar insertion. Already $j_E(0)$ differs from the crystal momentum at linear order in P for this pair.

Use equal populations along a closed guide in one sense of travel, then its time reverse. Compare stationary preparations, with no transport of the detector or change of its platform. The real on-site and link operators $j_z=-\partial H/\partial u_z$ are individually time even. Their expectations in the two preparations therefore agree **site by site**. The half difference of the scalar fields at every transfer is zero at leading exchange, before any multipole expansion. This includes the conversion and the open attraction in the state. A reversed stream of aligned pairs also fails. For a translating distribution, remove ordinary motion of its centre. The free scalar kernel for a rigid source samples $\omega=q\cdot v$ and is even in v off the radiation poles. Neither a retarded transient nor advection of a density profile is the stationary transverse response.

For comparison supply a symmetric conserved continuum tensor, signature $(-+++)$, Fourier convention $e^{-iq\cdot x}$. A translating packet has integrated $T^{0i}=P_i$. For a stationary localised source let $g_i=T^{0i}$, $\mathbf S=\int x\times g\,d^3x$. Conservation gives $\int g_i=0$ and $\int(x_i g_j+x_j g_i)=0$ by integrating divergences weighted by $x_i$ and $x_ix_j$. Thus at small **nonzero** transfer,
$$
 g(q)=\frac{i}{2}q\times\mathbf S+O(|q|^2).
$$
This assumes finite second moments. Keep the linear term. In the [weak metric control, Eqs. (68–69)](https://arxiv.org/pdf/1403.7377), write $b_i=g_{0i}^{\rm metric}$ to linear order and take the transverse stationary part,
$$
 b(q)=-\frac{16\pi G_N\mu}{q^2}g(q),\qquad
 b(x)=-2G_N\mu\frac{\mathbf S\times x}{|x|^3}+\cdots,\qquad
 \mu=\tfrac12(1+\gamma+\alpha_1/4).
$$
An equatorial loop of radius R oriented about $+\mathbf S$ has opposite-direction travel-time difference $2\oint b\cdot dx=-8\pi G_N\mu |\mathbf S|/R$ at leading order. Take its half difference between spin orientations, $\Delta t_{\rm odd}$, keeping the loop orientation fixed. With the clock potential $\Phi=G_N M/R$ of the same source, $-M\Delta t_{\rm odd}/(8\pi\Phi|\mathbf S|)=\mu$. Einstein gravity gives one. P64 gives zero scalar contribution to this diagnostic, with no general PPN description. A gyroscope would test $-\nabla\times b/2$ independently. Reversing a detector path alone leaves platform rotation in the result.

**What is spinning?** P64 has no intrinsic spin. The guide tests orbital circulation. In the tensor control the total rotation generator includes both orbital and intrinsic angular momentum. For instance $g_{\rm spin}=\nabla\times s/2$ integrates to zero momentum but contributes $\int s$ to $\mathbf S$ by parts. A hypothetical material vector can couple with an independent coefficient to this curl without changing a uniform translation test. Distinguish a polarised sample at rest from a mechanically rotating unpolarised sample. For the total relativistic spin-half tensor the ordinary constraints $A(0)=1,\ B(0)=0$ leave the spin coupling $A(0)+B(0)=1$ intact ([Lowdon et al., §4](https://arxiv.org/pdf/1707.06313), [arbitrary massive spin, Eq. (19)](https://arxiv.org/pdf/1905.11969)). They do not determine a material vector or its propagator.

**Attack with hidden flow.** Include the drive, return path, supports and anything co-rotating inside the measuring surface. An equal and opposite return angular momentum can erase the leading dipole even for Einstein coupling. Opposite flows at different radii can leave higher moments. A polarised background kept fixed while reversing only the ring invalidates the time-reversal comparison. Test both orientations, several radii, a matched like pair and independent angular momentum budgets, including any exchanged torque. For a postulated vector with charges $1,-k$ on a visible current and a co-moving fraction $\epsilon$, the exterior factor is $1-k\epsilon$. A bare probe can see a sign reversal where a second identical body sees its square. This is the [D259 countermodel](../same-mass-clocks/BREAK.md), outside the fixed-current equilibrium assumptions of [the sign test](../same-mass-clocks/THEOREM.md). Such a vector would be a second interaction in P64. A wall that changes state under reversal may also fake a scalar difference. It cannot give the specified time-reversed pair that difference.

## Stress, optics and the limits of the comparison

* For a stationary isolated conserved tensor $\int T^{ij}=0$ by integrating $\partial_k(x^i T^{kj})$. Restricting the volume leaves a surface traction moment and external forces. For a radiation-filled box, isotropic radiation has $\int T^{ii}=E_{\rm rad}$ with i summed. The walls supply the opposite integral. A scalar coupled to $T^{00}-T^{ii}$ and a tensor mass source proportional to $T^{00}+T^{ii}$ then both count the total rest energy, though radiation alone would give zero and twice its energy. See [Hui and Nicolis, Eqs. (4–9)](https://arxiv.org/pdf/1009.2520). Stress balance cannot enforce P64's response to an independently changeable contact. A self-balanced stationary medium can still have nonzero $\langle n_A n_B\rangle$.
* At finite transfer a conserved addition $(\partial^\mu\partial^\nu-\eta^{\mu\nu}\Box)F$ changes local stresses without changing the integrated generators for localised F. A regular spinless stress form factor multiplying $q_iq_j-\delta_{ij}q^2$ thus requires independent information. In a scalar trace its two powers of q remove the massless monopole pole. A longitudinal part drops out against a conserved tensor probe. Extended profiles, tides and higher moments still need their own measurements. See [the stress comparison](CURRENTS.md) and [Polyakov and Schweitzer, §§IV–V, IX](https://arxiv.org/pdf/1805.06596). The material's preferred lattice supplies neither an exact continuous boost symmetry nor a unique prescription for coupling a spatial strain to every interaction.
* Use common site coordinates and reference time. A static metric $ds^2=-(1-2u)dt^2+(1+2\gamma u)dx^2$ would give a fixed proper rod coordinate length $\ell_0(1-\gamma u)$, signal speed $1-(1+\gamma)u$ and a nonrelativistic $P^2/(2m)$ coefficient $1-(1+2\gamma)u$, from the mass shell. Test rod strain, both polarisations, round trips and free dispersion independently [as in D273](../relational-response/GATES.md). The A and B kinetic slopes would require $\gamma=0$. The free linear scalar wave, if used as the signal with its unperturbed speed set to one, has no speed shift in a uniform background and would require $\gamma=-1$. P64 specifies no independent photons or physical rod law. Changing an optical stiffness by hand would add its own energy response to the source. Matching a clock and a chosen light path leaves the odd loop test untouched.
* For a weak source with radius R the field energy scales as $G_N M^2/R$. In a nonlinear metric theory its contribution to the exterior potential is relatively of order $G_N M/R$ in these units. Compare a consistent total mass including interaction and field contributions, without counting binding twice or assigning a unique local energy to the gravitational field. The linear scalar energy has no direct self-source in PAIR. At fixed regulator its relaxation changes the leading exchange result at higher order. Enlarging a fixed-density sample indefinitely at fixed coupling loses weak compactness. Taking a distant-field limit first for a finite sample does not justify that extrapolation.

[D263's wave bound](../one-stuff/WAVE-DRAG.md) relates $P_T/P_E\ge\mu/c_T^3$ for the **same motion**, given one metric coupling to total conserved stress including field stress, scale-free linear response over the relevant range, isotropy, a finite cone, positive absorption and fast vector and tensor modes. P64 supplies neither that coupling nor tensor waves. Assigning a tensor speed to its scalar would misuse the bound. Likewise an arbitrary independently fitted transverse pole would need to pass the dynamical assumptions before the inequality could be invoked.

**Left open.** What microscopic symmetry would determine the mixed work derivative and also select the transverse dipole of this same interacting material? A binding sweep can reject a candidate without fixing that second response.
