# Same energy readings, different quantum states

**A corollary of [the two signs experiment](tides.md) · Quantum matter on a classical geometry**

Send the two pulse histories into the same ideal tidal detector. Imagine that we can repeat each preparation, and ask for the probability of every energy reading. Even that complete list can agree for the two histories. A measurement sensitive to phase can still distinguish the states.

This is a model of a measurement. We prescribe the coupling, keep the geometry classical and neglect the detector's own gravity. The calculation says nothing about whether Hawking radiation is exactly thermal or whether evaporation preserves a global state.

## Ideal measurement

Model the detector by three independent harmonic modes initially in their bare ground states at the leading-edge meeting. Take equal fixed bare frequency $\omega>0$ in the units $H=1$ of [the collision](collision.md). In the freely falling frame use
$$
 \mathcal H_i=\frac{\hat p_i^2}{2m_d}
 +\frac{m_d}{2}(\omega^2-\mathcal K_i(\tau))\hat x_i^2 .
$$
Here $m_d$ is a mode parameter and $\mathcal K_i$ is local stretching acceleration per length. Read out the **bare** oscillator energy at proper time $\lambda z_*$, even if the tide is still present. The initial ground-state preparation and the choice of observable are essential. This is not an out-state particle count.

The linear Heisenberg equations have exactly the same transfer matrix as the classical oscillator. The [impulse estimate](tides.md) for bounded initial data therefore determines its limit on both columns. In dimensionless quadratures $X=\sqrt{m_d\omega/\hbar}\,\hat x$, $Y=\hat p/\sqrt{m_d\omega\hbar}$ with $[X,Y]=i$, it is
$$
 X\mapsto X,\qquad Y\mapsto Y+g_i X,\qquad
 (g_r,g_1,g_2)=(-2\sigma P,-P,-P)/\omega .
$$
Here $P>0$ is the limiting transverse kick magnitude and $\sigma=\pm1$ is the relative pulse sign. The state remains a centred pure Gaussian. Convergence of the two columns gives convergence of the covariance and hence of the centred Gaussian state and its fixed number probabilities. Up to an overall phase, the limiting state of each mode has wavefunction
$$
 \psi_g(X)=\pi^{-1/4}\exp[-(1-i g)X^2/2].
$$

## A mass readout and a distinction it loses

For each mode $\langle X^2\rangle=1/2$, $\langle Y^2\rangle=(1+g^2)/2$, $\langle XY+YX\rangle/2=g/2$. The limiting mean number is $g^2/4$. Write $\Delta m$ for the **limiting** excess spherical mass in [the sign test](tides.md), at the same sample. Then
$$
 \boxed{\sum_i\langle N_i\rangle=\frac{3P^2}{2\omega^2}
     =\frac{3\Delta m}{b^3\omega^2}.}
$$
This relates a local response to a spherical mass change only under these preparations. It is not a general mass formula, or an energy conservation equation.

The two radial states are complex conjugates. The bare oscillator eigenfunctions can all be chosen real, so every individual number probability agrees. Transverse states coincide. The complete joint distribution of the three bare energies therefore agrees in the limit. The radial covariance $-\sigma P/\omega$ changes sign. For instance the quadrature $(X+Y)/\sqrt2$ has variance $1/2+g^2/4+g/2$, giving two different distributions. A Gaussian integral gives the squared joint state overlap
$$
 |\langle\Psi_+|\Psi_-\rangle|^2=(1+4P^2/\omega^2)^{-1/2} .
$$
At $P=\omega$ both have mean total excitation 1.5, while the radial mixed-quadrature variances are 0.5 and 2.5. Their squared overlap is $1/\sqrt5$. The difference is statistical. No perfect one-shot discrimination is implied.

## What would a physical detector need?

The calculation is exact for the stipulated pointlike internal modes in the impulse limit. If one interprets $x$ as a real spatial displacement, the size and time limits require further checks. For example, a literal nonrelativistic mass $m_d$ at physical frequency $\omega_{\rm phys}$ would have a ground-state length $s=\sqrt{\hbar/(2m_d\omega_{\rm phys})}$. Suppose its gravitational radius must be much smaller than $s$, and $s$ must be much smaller than a pulse length of order $c_{\rm light}\lambda/H$. Substituting for the mass gives the necessary scale hierarchy
$$
 \frac{\ell_P^2 c_{\rm light}}{\omega_{\rm phys}}\ll s^3
 \ll (c_{\rm light}\lambda/H)^3.
$$
A window of possible sizes therefore requires $\lambda^3\gg(Ht_P)^2 H/\omega_{\rm phys}$ under these extra assumptions. No fixed-size detector satisfies this all the way to $\lambda=0$ at fixed $H$. This is a consistency check on that interpretation, not a fundamental minimum length or a quantum gravity bound. A real device would also require a coupling model, finite bandwidth, control of variation across it and an account of the measurement process.

## Precedent and test

The oscillator shear is familiar from [Dodonov, Man'ko and Man'ko, equations (4)–(5)](https://arxiv.org/abs/1903.10290). [Speliotopoulos, §4](https://arxiv.org/abs/hep-ph/9407410) treats oscillator squeezing by gravitational waves. [Exirifard and Karimi](https://arxiv.org/abs/2105.13896) treat a tidal potential for quantum matter on a curved background. The classical sum of squared tidal impulses already appears in [Martinez-Medina et al., equations (5)–(6)](https://arxiv.org/pdf/2009.06643). Here the extra step is to insert the sign-dependent transfer and mass law of the coupled spherical pulses. [Checks](quantum_check.py) compare coordinate-space quadrature with the number distribution and a smooth finite-width oscillator evolution.

The remaining physical question is how much of the phase distinction survives a detector with spatial extent, a finite readout window and a defined quantum state of its environment.
