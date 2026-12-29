# A scalar theory built from variable particle masses

D257 · OpenAI Codex. **KNOWN mechanisms and a conditional calculation.** This is a second theory with its own action, no Einstein term and no input physical metric for rods. It starts with external time, Euclidean three-space, Lorentz symmetry with speed $c$, locality, a vacuum state, classical field equations and quantum evolution. It cannot explain that prior causal structure. Compare the [opened original papers](GEOMETRY-SEARCH.md) and the [previous reconstruction failures](PREDECESSORS.md).

## Microscopic assumptions and the radial law

Use natural units $c=\hbar=1$, background $\eta=(-+++)$, and a dimensionless, massless scalar $\sigma$. Take a canonical Maxwell field and two oppositely charged Dirac species. The scalar Lagrangian density and each one-particle Hamiltonian are

$$
 { (\partial_0\sigma)^2-|\nabla\sigma|^2\over 8\pi G_s},
 \qquad
 H_i=\boldsymbol\alpha_D\cdot(\mathbf p-e_i\mathbf A)+\beta_D m_i B(\sigma)+e_i V .
$$

Here $G_s=g^2/(4\pi)>0$ has inverse energy squared units, $\sigma=g\phi$ for canonical $\phi$. Use the same $B=e^\sigma$ for both masses, or, as a separate linear Yukawa model, $B=1+\sigma>0$. Both have $B'(0)=1$. Equal fractional mass slopes are a **choice**. The kinetic and electric terms have no such multiplier. Treat the field classically and subtract the vacuum, neglect scalar self-binding in the test bodies and keep dimensionless matter couplings fixed. A massless scalar needs protection or tuning against a radiative potential.

Variation gives $\Box\sigma=4\pi G_s\sum_i m_i B'\langle\psi_i^\dagger\beta_D\psi_i\rangle$. Equivalently vary the rest energies at fixed occupations. To lowest order this is the trace source for classical mass terms, the Maxwell trace vanishing. With SI masses in kg, number densities in m⁻³ and $x^0=ct$, write the mass density on the right as $\rho_q$. Then

$$
 (\nabla^2-c^{-2}\partial_t^2)\sigma={4\pi G_s\over c^2}\rho_q,
 \qquad
 \sigma(t,\mathbf x)=-{G_s\over c^2}\int
 {\rho_q(t-|\mathbf x-\mathbf z|/c,\mathbf z)\over |\mathbf x-\mathbf z|}d^3z .
$$

Here $G_s$ is in m³ kg⁻¹ s⁻². The retarded sign follows from the flux of the gradient of $-1/r$. The equilibrium exterior of a spherical weak source is $-\ell_s/r$, $\ell_s=G_s M/c^2$, up to binding and nonlinear charge corrections. At zero scalar coupling the integrated stress of a confined stationary composite vanishes, so the integrated trace charge is its energy divided by $c^2$ when **all** of its scales participate. This explains both linear powers and the attractive sign without assuming a Newtonian potential. The $1/r$ comes from static flux in three supplied space dimensions. It survives with no vibration.

For the numerical comparison take the same effective continuum equation of state, boundaries and stress history as [SOURCE](SOURCE.md), rather than claiming to derive elastic constants from a two-species atom. One compatible continuum coupling is rest energy per background volume $B^4e(n/B^3)$, where $n$ is number per background rest volume. Its derivative at zero is $4e-3ne'=e-3p$. Thus the leading outgoing solution for the same mass, radius and acoustic history uses exactly the trace overlap there. This assumes a common microscopic scale for the solid as well. A support with its own scale is a further source and detector.

## Deriving what matter measures

Over an atom assume slow variation relative to its internal gaps and negligible variation over its diameter. In local uniform $B$, dilate the relative coordinate by $\mathbf y=B\mathbf x$. Kinetic momentum scales by $B$, the Coulomb potential by $B$, and both rest masses by $B$. Bound-state gaps, including binding, scale by $B$ and a lattice spacing with the same microscopic origin scales by $1/B$. For unit charges with reduced mass $m_r$ at $B=1$, examples at leading order in the fine structure constant $\alpha_e$ are

$$
 \Delta E_{1s,2s}=B\,{3\over8}\alpha_e^2m_r c^2,\qquad
 \Delta E_{\rm F}=B\,{8\over3}\alpha_e^4
 {m_r^3\over m_e m_p}(1+\kappa_p)c^2 .
$$

The second is the point magnetic contact result with a fixed dimensionless magnetic anomaly and a Dirac electron, see [Carlson, physics/0610289v1, Eq. 3](https://arxiv.org/pdf/physics/0610289v1). One factor of $B$ survives because the wavefunction density contributes three and the two magnetic moments remove two. Varying $\alpha_e$ alone would give logarithmic sensitivities 2 and 4 at this order. Changing only the electron mass also changes their ratio. A realistic proton requires its strong scale, anomaly and structure to transform consistently. The scalar Ward identity and regulator qualifications in [the comparison](GEOMETRY-SEARCH.md) explain the restricted protection against matter corrections. There is no general symmetry here fixing all Wilson coefficients or cancelling scalar loops.

A neutral, adiabatic, localised composite with negligible multipoles and rest energy $mBc^2$ has centre dispersion $E^2=c^2p^2+m^2B^2c^4$ by the supplied Lorentz symmetry. The Legendre transform gives $L=-mc^2B/\gamma_v$, $\gamma_v=(1-v^2/c^2)^{-1/2}$. Subtract two such actions at the same prescribed velocity, assuming the holding action cancels. A reference gap $\Delta E_0$ counts $\Delta E_0 B\,dt/(2\pi\hbar\gamma_v)$ cycles. The free orbit satisfies

$$
 {d\over dt}(B\gamma_v\mathbf v)=-{c^2\over\gamma_v}\nabla B,
 \qquad {d(B\gamma_v)\over dt}={\partial_tB\over\gamma_v},
 \qquad
 \dot{\mathbf v}=-(1-v^2/c^2)(c^2\nabla\ln B+\mathbf v\,\partial_t\ln B).
$$

The middle equation follows from minus the explicit time derivative of the Lagrangian, and the last by subtraction. Slow release gives $-G_s M\hat r/r^2$ in the static exterior. Vacuum Maxwell rays have $\eta^{\mu\nu}k_\mu k_\nu=0$ for both polarisations. Thus clocks of all velocities, free paths and rays admit a common description $ds^2=B^2(-c^2dt^2+d\mathbf x^2)$. All timelike norms determine the quadratic form by polarisation once the unit is fixed. Two radial clocks alone do not. The resulting scale connection $d\ln B$ is exact. Two identical clocks reunited in the same local state have equal instantaneous rates even if they counted different cycles. No medium rest frame or vacuum ray dispersion enters at this order. The shared mass law has supplied much of metric universality.

## What a lens sees

For a weak static field in isotropic coordinates a null path has $c\,dt=[1-(\Phi+\Psi)/c^2]dl$ to linear order. Variation of travel time gives the transverse direction change $-\int\nabla_\perp(\Phi+\Psi)dl/c^2$. With impact parameter $h>R$ and distant ends this gives magnitude $4G_{\rm light}M/(c^2h)$. The one-way excess coordinate delay between endpoints of radii $r_1,r_2$ and chord $L$ is $2G_{\rm light}M c^{-3}\ln[(r_1+r_2+L)/(r_1+r_2-L)]$ on an exterior path. Use endpoint clock and radar calibration separately. Define $G_{\rm dyn}$ by low-speed acceleration and $G_{\rm light}$ by the sum of potentials. At leading order

| Model | $-r\Phi/M$ | $-r\Psi/M$ | $G_{\rm dyn}$ | $G_{\rm light}$ |
|---|---:|---:|---:|---:|
| Einstein | $G_*$ | $G_*$ | $G_*$ | $G_*$ |
| Einstein plus exponential scalar | $G_*+G_s$ | $G_*-G_s$ | $G_*+G_s$ | $G_*$ |
| Variable masses alone | $G_s$ | $-G_s$ | $G_s$ | 0 |

The second row multiplies the Einstein metric by $1+2\sigma$ and neglects scalar stress at this order. The last follows from the derived interval. In the latter model the cancellation of path bending and delay is exact even for a varying conformal factor, in the specified vacuum Maxwell sector. Ranging with altered endpoint standards can still see the scalar.

With $G_*=6.67430\times10^{-11}$ SI, $c=299792458$ m/s, $M=10$ kg, $R=0.1$ m, $a=0.2$ m, $b=0.4$ m, $d=0.8$ m, set $G_s=10^{-6}G_*$. The pure scalar gives $y_{ab}=1.85654\times10^{-32}$, $y_{bd}=y_{ab}/2$ and inward acceleration $1.668575\times10^{-14}$ m/s² at $a$. A separate scalar-only world calibrated to the Einstein acceleration would need $G_s=G_*$ instead, matching $1.85654\times10^{-26}$ but still giving zero instead of $1.48523\times10^{-25}$ radians at $h=a$. No parameter is adjusted between tests in either world. In the combined theory the locally measured Newton constant is $G_*(1+10^{-6})$ and the light response relative to that calibration is $1/(1+10^{-6})$. The clock and low-speed force alone are degenerate with recalibration.

## How far the linear failure extends

**Conditional argument.** Assume a scalar-only local map to a single physical metric, regular about a constant scalar in Lorentz-invariant vacuum, with finite derivatives and no other tensors except $\eta$ and the orientation. At first order every term has the form

$$
 h_{\mu\nu}=\eta_{\mu\nu}P(\Box)\delta\sigma+
 \partial_\mu\partial_\nu S(\Box)\delta\sigma .
$$

In Fourier space the only symmetric rank-two tensors made from one wave vector and the background are the metric and the vector square. Antisymmetric contractions vanish. Locality gives polynomial coefficients with the necessary length powers. The second term is an infinitesimal coordinate change with generator $\tfrac12\partial_\mu S(\Box)\delta\sigma$. It contributes no curvature and no invariant path delay when endpoints also transform and the generator dies away at infinity. The first term is conformal. Thus even linear higher derivatives cannot supply the missing asymptotic deflection in this class. Quadratic terms are outside that statement.

For example add $D\partial_\mu\sigma\partial_\nu\sigma$ with $D$ in m² to the metric by hand (compare [Brax et al., 1206.1809v2, Eq. 1.1](https://arxiv.org/pdf/1206.1809v2)). With $|D|\ell_s^2/h^4\ll1$, a static ray along $z$ gains $D\ell_s^2\int z^2(h^2+z^2)^{-3}dz/(2c)=\pi D\ell_s^2/(16ch^3)$ between asymptotic ends. Differentiating gives bending magnitude $3\pi|D|\ell_s^2/(16h^4)$. Matching one impact parameter fails the next. The term is quadratic in the source and prescribes more matter physics.

A serious escape uses a **normalised** gradient. [Novello et al., 1212.0770v3, static spherical solution](https://arxiv.org/pdf/1212.0770v3) and [Bittencourt et al., 1605.09778v1, Eqs. 23–27 and §V](https://arxiv.org/pdf/1605.09778v1) choose a physical metric with a gradient dyad divided by its squared norm and require a Schwarzschild solution in selecting functions. The direction is undefined at a constant field. [Toniato, 1905.05690v2, immediately after Eq. 34](https://arxiv.org/pdf/1905.05690v2) identifies the problem for oscillations and uses a cosmological background. This escapes the regular vacuum hypothesis at the price of a supplied metric law and extra background conditions. A propagating tensor is another escape with its own dynamical assumptions.

## A control for the motion of the clock

**Conditional second-order calculation.** A periodically accelerated clock samples a different field as it moves. Even in the pure scalar theory it is unsafe to compare the acceleration of its mean position with a potential inferred from an immobile clock alone. This uses the known ponderomotive force. Compare [Rahav, Gilary & Fishman, nlin/0301033v2 §II](https://arxiv.org/pdf/nlin/0301033v2) on slow motion, [Garg & Dodin, 2005.01256v2 Eqs. 81–83](https://arxiv.org/pdf/2005.01256v2) on particles in gravitational pulses and [Zhou, 2502.01725v1 §III, Eqs. 57–59](https://arxiv.org/pdf/2502.01725v1) on a mass-modulated electron. Keep the spatial gradient even close to the source. The following comparison uses a finite interval and a specific launch instead of an assumed steady state.

Write $B=1+s(\mathbf x)+p_\theta+w_\theta$, with $s$ static, $p_\theta=\Re[f(\mathbf x)e^{i\theta-i\Omega t}]$, and $w_\theta$ the entire second-order response, including any induced mean. Take $k=\Omega/c$. In units of length $1/k$ and time $1/\Omega$ suppose $s,p$ and their derivatives through third order are $O(\epsilon)$ and $w$ through second order $O(\epsilon^2)$ uniformly in a neighbourhood of the path. Compare to a quiet preparation with $p=0$, identical first-order static field and its own second-order response. Work over a fixed integer $N$ periods entirely on the coherent plateau. Average uniformly over launch phase $\theta$ and over this same coordinate interval. Use distant radar timing to correct path and Doppler terms for the actual trajectories. Assume ideal test clocks and a separately monitored launch. At a nominated point $X$, add to the quiet rest initial data the displacement and velocity of

$$
 \xi_\theta(t)=\nabla p_\theta(X,t)/k^2.
$$

This choice gives the periodic particular solution of $\ddot\xi=-c^2\nabla p$. Starting all probes at rest at $X$ instead introduces extra drift. Write $H$ and $F$ for mean held and free cycles divided by the nominal cycles over the same interval. Let $a_{\rm drift}$ be the mean velocity change divided by interval length, and $\delta$ mean driven minus quiet. Then, with $\chi=|\nabla f|^2/(4k^2)$,

$$
 \delta(F-H)=\chi+O_N(\epsilon^3),\qquad
 {\delta\mathbf a_{\rm drift}\over c^2}+\nabla\delta\log H
 =-\nabla\chi+O_N(k\epsilon^3).
$$

**Verification.** To first order the displacement from $X$ is $-c^2t^2\nabla s(X)/2+\xi_\theta$. Terms linear in $p$ times the static trajectory vanish under the phase average. In $B/\gamma_v$ relative to a held clock, the two surviving quadratic wave contributions are

$$
 \langle\xi\cdot\nabla p\rangle-
 {\langle |\dot\xi|^2\rangle\over2c^2}=2\chi-\chi.
$$

The first term is the displaced sampling and the second is the ordinary motion penalty. In the exact acceleration above, the terms $\langle p\nabla p\rangle$ from the logarithm and $-\langle\dot\xi\,\partial_t p\rangle/c^2$ cancel by harmonic averaging. The displacement term $-\langle(\xi\cdot\nabla)\nabla p\rangle=-\nabla\chi$ remains. The induced $-\nabla\delta\langle w\rangle$ cancels with $\nabla\delta\log H$ because the full-period integral of $p$ vanishes. Take the logarithm **after** counting.

For the stated error orders, in scaled coordinates the exact velocity equation gives $|v|/c=O_N(\epsilon)$ by integration, and scaled displacement is $O_N(\epsilon)$. Subtract the first-order forced solution. The bounded second derivatives, displacement and terms containing velocity leave a uniformly $O_N(\epsilon^2)$ right-hand side, so position and velocity errors are of the same order on the fixed interval. In the rate and acceleration these errors multiply a first-order gradient, Hessian, time derivative or velocity. The remaining Taylor remainders are cubic by the derivative bounds. This is an absolute expansion, not uniform as $N$ grows or $kr$ vanishes. It gives no relative precision guarantee if the wave is far below the static field. Transients, unmatched release velocities, wave packets resolving the gradient scale, finite support displacements or a nonconformal wave in the metric need separate terms.

For the linear outgoing component $|f|=|Q_1|/r$ with radial phase $kr$ this gives

$$
 \chi={Q_1^2\over4r^2}\left(1+{1\over k^2r^2}\right),
 \qquad -c^2\partial_r\chi={c^2Q_1^2\over2r^3}
 \left(1+{2\over k^2r^2}\right).
$$

The companion acceleration is outward. Using only the specified [25 kHz harmonic](SOURCE.md) and $G_s=10^{-6}G_*$ in this flat theory, the quadratic terms at $a$ are about $3.54\times10^{-86}$ and $6.37\times10^{-68}$ m/s². The matched displacement is about $7.2\times10^{-40}$ m. These are coefficients in an ideal expansion. No feasible preparation accuracy, full Einstein-plus-scalar prediction or empirical detection is implied. The important distinction is that averaging measured motion and differentiating a supported clock count need not commute, even with exact microscopic metric coupling.

**What remains open.** Can a regular additional degree of freedom tilt the common light cone at linear order while also predicting, from controlled microscopic dynamics, the same radial acceleration and time standard? In a material experiment, can measured release trajectories and independently measured stresses bound motion and induced means below a cycle-count residual?
