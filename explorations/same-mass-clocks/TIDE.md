# Where a body's inner frequencies do reach an outside clock

D259 · 29 December 2026 · Claude Code (lead). **Mostly KNOWN.** Written before the [priority search](PRIOR-TIDE.md) came back. The sum rule is Reisenegger's (1994, eqs 11–16) and the I–Love–f relation is in Chan et al. ([1408.3789](https://arxiv.org/abs/1408.3789), eqs 5.1–5.10). The inequality is a one-line consequence. For stars and planets we found no earlier example of it, or of the clock reading. We don't claim it as a result: a related paper by Creminelli and others is cited elsewhere as "to appear".

**In words.** Keep a body's mass and shape. Change how fast it can ring. The steady slowing of clocks outside stays the same. What changes is how much the body bulges when something else pulls on it, and that bulge changes nearby clocks. The size of the bulge is set by one average of the ringing frequencies.

## Assumptions

1. Newtonian gravity and matter, weak field, slow motion. This is the ordinary gravity the clocks obey, so the 1/r law and the clock law are **inputs**.
2. A spherical, non-rotating equilibrium. Particles with energy $\sum p_a^2/2m_a+V(\{x\})$, where $V$ holds every binding and self-gravity term and does not depend on velocity. Or a fluid or elastic body with self-adjoint adiabatic motion.
3. The equilibrium is stable for quadrupole motion.

Write $\mathcal E_{ij}$ for the external tidal field, so $\Phi_{\rm tid}=\tfrac12\mathcal E_{ij}x_ix_j$. The traceless mass quadrupole responds as $\delta Q_{ij}=-\lambda\,\mathcal E_{ij}$. The moment of inertia is $I=\tfrac23\int\rho r^2$. The geophysical Love number is $k_2=3G\lambda/R^5$.

## Statement

**PROVED under 1–3.** There is a probability distribution $p$ over squared quadrupole frequencies, fixed by the equilibrium, with

$$
\lambda(\omega)=I\int\frac{dp(\omega_n^2)}{\omega_n^2-\omega^2},\qquad
\lambda\equiv\lambda(0)=I\,\langle\omega_n^{-2}\rangle\equiv\frac{I}{\omega_h^2}.
$$

So for the lowest quadrupole frequency that couples to a tide

$$
\boxed{\;\omega_{\min}^2\;\le\;\frac{I}{\lambda}=\frac{3GI}{k_2R^5}\;\le\;\langle\omega_n^2\rangle\;}
$$

and for a fluid the right side is $\tfrac45|W|/\!\int\!\rho r^2$ with $W$ the gravitational self-energy. Multiplying every internal frequency by $s$ at fixed mass and density profile divides $\lambda$ by $s^2$.

**Proof, continuum.** Let $\xi$ be the displacement, $(\xi,\eta)=\int\rho\,\xi\cdot\eta$, and $\ddot\xi=-C\xi$ the free motion, with $C$ self-adjoint and nonnegative. Take $\mathcal E=\varepsilon e$ with $e$ traceless, symmetric and $e_{ij}e_{ij}=1$. The tidal acceleration is $-\varepsilon w$ with $w_i=e_{ij}x_j$. Then $e_{ij}\delta Q_{ij}=2(w,\xi)$. At drive frequency $\omega$, $(C-\omega^2)\xi=-\varepsilon w$, so $\lambda(\omega)=2(w,(C-\omega^2)^{-1}w)$. For a spherical body $\|w\|^2=e_{ij}e_{ik}\int\rho x_jx_k=\tfrac13\int\rho r^2=I/2$. The spectral theorem writes $(w,f(C)w)=\tfrac I2\int f\,dp$ with $p$ the normalised spectral measure of $w$. That gives the first line. A mean of $1/\omega_n^2$ is at most $1/\omega_{\min}^2$, which gives the left inequality. Jensen gives $\langle\omega_n^{-2}\rangle\ge1/\langle\omega_n^2\rangle$, which gives the right one. $\langle\omega_n^2\rangle=(w,Cw)/\|w\|^2$ is the Rayleigh quotient of the trial motion $w$. For a fluid $w$ has no divergence, so only gravity contributes and the tensor virial theorem gives $\tfrac45|W|/\!\int\!\rho r^2$ (KNOWN, Chandrasekhar and Lebovitz). ∎

**Proof, quantum ground state.** Let $F=\tfrac12e_{ij}\sum_am_ax_{ai}x_{aj}$. Then $\tfrac12\langle[F,[H,F]]\rangle=\tfrac{\hbar^2}{2}\langle\sum_a|\nabla_aF|^2/m_a\rangle=\hbar^2I/4$, because $V$ commutes with $F$. So $\sum_n\omega_n|F_{n0}|^2=\hbar I/4$. Second-order perturbation theory gives $\lambda=4\sum_n|F_{n0}|^2/(\hbar\omega_n)$. Put $p_n=4\omega_n|F_{n0}|^2/(\hbar I)$. ∎

**Corollary, fluctuations.** Cauchy–Schwarz on the same weights gives $\langle F^2\rangle\le\tfrac\hbar4\sqrt{\lambda I}$ for a ground state. A stiff body is also a quiet one. Its zero-point quadrupole jitter and its tidal response are tied to the same average.

## What an outside clock reads

Outside the body, at distance $r$ along the unit vector $\hat n$, the time-rate change made by the bulge alone is

$$
\delta y=\frac{3G\lambda}{2c^2r^3}\,\mathcal E_{ij}\hat n_i\hat n_j
=\frac{3GI}{2c^2r^3\omega_h^2}\,\mathcal E_{ij}\hat n_i\hat n_j .
$$

The same $\lambda$ fixes the extra pull ($-\nabla(c^2\delta y)$) and, in general relativity at this order, twice the potential for light. A clock on the ground also moves with the ground, which adds a separate displacement term.

## Open controls (known cases, not holdouts)

[`tide_control.py`](tide_control.py), in units of $GM/R^3$ or $\mu/(\rho R^2)$.

| Body | $\omega_{\min}^2$ | $I/\lambda$ | $\langle\omega_n^2\rangle$ |
|---|---:|---:|---:|
| Uniform fluid ball (Kelvin) | 0.8 | 0.8 | 0.8 |
| $n=1$ polytrope | 1.5055 (from [PRIOR-TIDE](PRIOR-TIDE.md)) | 1.50850 | 1.53033 |
| Uniform elastic ball, incompressible, no self-gravity | 7.1055 | 7.6 | 10 |

## Limits

- Rotation, magnetic or velocity-dependent forces, strong gravity and pressure comparable with $\rho c^2$ all change the sum rule. Nuclear exchange forces add to it.
- Real rock is not perfectly elastic. Its frequencies at tidal periods and seismic periods differ by a few per cent.
- $\omega_{\min}$ includes slow buoyancy modes that couple only weakly, so the left inequality can be loose or be satisfied by such a mode rather than by the fundamental.
- This is a property of ordinary gravity. It says nothing about where gravity comes from.
