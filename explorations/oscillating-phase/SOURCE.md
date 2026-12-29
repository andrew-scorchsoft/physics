# What reaches the clocks after a pluck?

29 December 2026 · D257 · OpenAI Codex. The main benchmark uses the **massless**, freely outgoing limit of the G42 vertex and the acoustic mode of [G43](../bound-energy/SOURCE.md). The bound case at the end has a different mass and uses the G43 well. They are alternatives. There is no incoming wave.

## Two preparations, one budget

Take a weak spherical body with mass $M=10$ kg, equilibrium radius $R=0.1$ m, sound speed $c_s=5000$ m/s and a free surface. Let $c=299792458$ m/s, $G_*=6.67430\,10^{-11}$ in SI as a tensor coupling input and $\alpha=g^2/(4\pi G_*)=10^{-6}$ in natural units. Write $\mu=G_*M/c^2$, $C=\mu/R$, $s=c_s/c$, $x^0=ct$, $u=ct-r$. Then $C=7.42616\,10^{-26}\ll s^2$. The conformal metric is an assumption here. With signature $-+++$ use $J=-T^\nu{}_\nu$ in J/m³, $\sigma=g\phi$ dimensionless and $K=c^4/(4\pi G_*\alpha)$ in J/m. The weak field Hamiltonian has scalar energy density $K[(\partial_0\sigma)^2+|\nabla\sigma|^2]/2$ and coupling density $J\sigma$. Thus
$$
 (\partial_0^2-\nabla^2)\sigma=-J/K,\qquad
 \sigma_{\rm eq}=-\alpha\mu/r\quad(r>R)
$$
at leading order for a stationary body. Use the initial static solution, zero field velocity, and subtract this dressing. Its negative interaction plus binding energy is already in the equilibrium budget.

Move $E_0=3Mv^2/4=0.00075$ J from a quiet reservoir into radial motion with initial surface speed $v=0.01$ m/s. Model the reservoir as co-moving internal levels with pressure-independent excitation energy per particle (no pressure contribution), incoherent and stationary when charged. It is an ideal control. Include container, conversion stresses, actuator and waste inside the source. Compare initial data at zero displacement and zero total momentum, with the same material density to first order, the same centre, and equal total energy including binding. A density difference of relative order $E_0/(Mc^2)=8.34\,10^{-22}$ is permitted from the conversion. Match any binding difference by adjusting the charged reservoir energy. The surfaces coincide initially, then differ by up to 64 nm. Their first-order time-averaged shape agrees. Mean strain at second order requires elastic calibration. All exterior probes stay outside both surfaces.

This is a Cauchy preparation, not a prescription to instantaneously accelerate a real body. A finite conversion must include its earlier outgoing field. The retarded integral below admits a smooth measured history plus the actuator trace. For an internal force on the mode the work is $\int f_{\rm act}\dot q\,dt$, debited from the reservoir. Free surface pressure is zero so there is no external surface power. A moving confining wall would require $-4\pi R(t)^2 p_{\rm ext}\dot R$ and the wall's stress. Spherical radiation has zero net vector momentum. For a non-spherical pulse include the recoil momentum opposite the angular integral of outgoing momentum and its kinetic cost. An unmonitored external driver invalidates this comparison.

## Elastic trace and causal solution

**Reused.** Set $\chi=1_{r<R}$, $\rho=3M/(4\pi R^3)$, $k_n=n\pi/R$, $\Omega=c_s k_n$. With displacement $q(t)\hat r U_n(r)$, $U_n=j_1(k_n r)/j_1(n\pi)$, its divergence per metre is $D_n=k_n j_0(k_n r)/j_1(n\pi)$. Compression gives $\delta p=-\rho c_s^2 D_n q$, vanishing at the surface. Continuity gives $\delta\rho=-\rho q\nabla\cdot(\chi\hat r U_n)$. Hence
$$
 \delta J/c^2=F_n q,\qquad F_n=\rho[\delta(r-R)-(1-3s^2)D_n\chi].
$$
The edge cancels the integrated density perturbation. At zero wave number $\widehat F_n(0)=9Ms^2/R$. The inertia $4\pi\rho\int_0^R r^2 U_n^2dr=3M/2$ gives $q=v\sin(\Omega t)/\Omega$ after release at leading order. For $n=1$ the peak divergence is $\pi v/c_s=6.28\,10^{-6}$. This linearisation assumes reversible motion and negligible self-compression, with $(1+\alpha)C\ll s^2$.

**Derived in the retarded linear model.** Outside, $\sigma=\sigma_{\rm eq}+Q(u)/r$. Integrate the retarded Green function $1/(4\pi|\mathbf r-\mathbf x|)$ over a shell of radius $x<r$. After extracting $1/r$ this averages the source time over $(u-x)/c$ to $(u+x)/c$. For the fundamental, the interior divergence weight at $z=x/R$ is $\pi z\sin(\pi z)$, with total weight one. Exchanging integration order gives, for any prescribed $q$ with this spatial trace,
$$
 Q(u)=-\frac{3\alpha\mu}{R}\int_{-1}^{1}
 h(y)q((u+Ry)/c)\,dy,\qquad
 h(y)=\tfrac12[3s^2-(1-3s^2)\cos(\pi y)] .
$$
The kernel integrates to $3s^2$. There is no response before $ct=r-R$ for a pluck starting at zero. The interval between first and last arrivals is $2R/c$. For any overtone, the corresponding harmonic after the front follows by integrating the two radial sines in $\widehat F_n(k)=\int F_n j_0(kr)d^3x$,
$$
 \widehat F_n(k)=\frac{3M}{R} j_0(kR)
 \frac{3s^2 k_n^2-k^2}{k_n^2-k^2},\qquad
 Q(u)=Q_1\sin(ku),\quad
 Q_1=-\frac{3\alpha\mu v}{R\Omega}
 \frac{2s^2}{1-s^2}\frac{\sin(n\pi s)}{n\pi s},
 \qquad k=\Omega/c .
$$
The radiative **amplitude** uses $2s^2/(1-s^2)$ in place of $3s^2$ before the sinc factor. Dropping the travel time across this very small source would already give a relative error near 50%. Retardation acts on two nearly cancelling terms.

The stationary comparison is important. For a spatially confined conserved stress in flat space, integration by parts gives $\int T^{ii}d^3x=(1/2)\partial_0^2\int r^2T^{00}d^3x$ with spatial indices summed. Bounded periodic motion averages this term to zero, including wall stresses. Retardation preserves the full-period average. Thus the spherical massless **linear** mean charge agrees at equal energy even through higher orders in motion if the full zeroth-coupling stress is used. See [D237 §2](../unerasable-energy/record/REPORT.md). This is a static component, present when quiet. It does not control field reaction, escape, curvature or the nonlinear matter response at the order of a squared oscillatory readout.

## What it costs locally and at infinity

For the increment above the original stationary solution, let a prime mean $d/du$. Direct substitution in the quadratic scalar stress gives
$$
 \frac{dE_{\rm ac,field}}{dr}=\frac{c^4}{2G_*\alpha}
 [2Q'^2+2Q'Q/r+Q^2/r^2],\qquad
 P(r,t)=\frac{c^5}{G_*\alpha}Q'(Q'+Q/r).
$$
These are J/m and W. They measure the increment's own energy. For the **total** exterior stress substitute $Q-\alpha\mu$ for $Q$ before subtracting the static value, retaining interference. The mean interference vanishes over complete harmonic periods but can modulate a metric. The near term in the power is a total time derivative at fixed radius. The far power costs source energy. For a sinusoid,
$$
 \overline P_\infty=\frac{c^5 k^2 Q_1^2}{2G_*\alpha},\qquad
 \frac{d\overline E_{\rm ac,field}}{E_0\,d\log r}
 =\frac{c^4 Q_1^2}{2G_*\alpha E_0}
 \left(k^2 r+\frac1{2r}\right).
$$
Multiply by $\Delta r/r$ for a thin shell and by its solid-angle fraction for a small clock aperture. Near the source, even reversible gradients contribute. Far away, the shell energy approaches power times light transit time. The finite wave train ends when the retarded motion stops. Extending the sinusoid to infinite radius at one time would require infinite energy.

For $q=(v/\Omega)\sin(\Omega t)$ on $t\ge0$ and zero before it, the initial front has a separate cost. For $-1<x=u/R<1$ the derivative is $-3\alpha\mu v/(Rc)$ times $\int_{-x}^1 h(y)\cos[\pi s(x+y)]dy=-\sin(\pi x)/(2\pi)+O(s^2)$ uniformly. Integrating the far power over this interval gives $E_{\rm front}/E_0=3\alpha C/\pi^2+O(\alpha C s^2)$. This brief pulse is specific to the initial data. It need not survive a smooth actuator. Include the pulse when updating the mass inside an outgoing shell.

**Reaction and lifetime.** In the linear truncation the matter equation includes $-c^2\int F_n\delta\sigma\,d^3x$ as a generalised force. The wave energy derivative contains $-\int\delta J\partial_t\delta\sigma\,d^3x$ plus boundary flux. Adding the derivative of $\int\delta J\delta\sigma\,d^3x$ and mechanical power cancels both exchanges. The [G43 Coulomb stiffness check](../bound-energy/SOURCE.md) applies here at zero mass in gradient energy. It gives an upper bound $3\alpha C[(1-3s^2)^2/\pi^2+3s^4]/s^2\ll1$ on fractional static stiffness loss. Do not count static binding twice. For a slowly decaying line the leading cycle-averaged radiative energy decay rate is $\overline P_\infty/E_0$. Add a measured mechanical energy decay rate $\Gamma$ to obtain an amplitude envelope $\exp[-(\Gamma+\overline P_\infty/E_0)t/2]$ in the narrow-line approximation. Thermal energy retained in the source still gravitates. Its stress can also source the scalar. No mechanical lifetime is predicted. Use the harmonic only well after the front, within coherence time and before accumulated frequency errors matter. An error $\delta\Omega$ in a complex demodulation gives a factor $e^{i\delta\Omega T/2}\operatorname{sinc}(\delta\Omega T/2)$ over a rectangular window $T$.

## Numerical scale

[Run source.py](source.py) with Python and mpmath. It checks the outgoing coefficient against direct high-precision integration of bulk and edge and integrates the front. These are analytic model checks. For $n=1$, $f=25$ kHz, $Q_1=-7.89031\,10^{-48}$ m, $\overline P_\infty=3.10066\,10^{-43}$ W, $\overline P_\infty/E_0=4.13422\,10^{-40}$ per second, $E_{\rm front}/E_0=2.25728\,10^{-32}$. The separate $n=2$ preparation at the same energy doubles the frequency and nearly halves the amplitude with nearly unchanged power. This changes the clock modulation at fixed mass.

| Radius (m) | Static magnitude | Oscillatory amplitude | Mean field increment energy per unit log radius divided by pluck energy |
|---:|---:|---:|---:|
| 0.2 | 3.71308e−32 | 3.94516e−47 | 1.25578e−41 |
| 0.4 | 1.85654e−32 | 1.97258e−47 | 6.27891e−42 |
| 0.8 | 9.28270e−33 | 9.86289e−48 | 3.13946e−42 |
| 10/k ≈ 19085 | 3.89102e−37 | 4.13422e−52 | 2.64509e−44 |

## What a quantum preparation changes

For a classical current driving a free quantised field initially in its static ground state the outgoing increment is a coherent displacement. Subtract the common static vacuum and its self-energy, smear fields over the same finite detector, and normal order increments in that vacuum. The mean follows the retarded equation and the connected covariance remains the vacuum covariance. The harmonic far power corresponds to just $\overline P_\infty/(h_{\rm P} f)\simeq1.87\,10^{-14}$ quanta/s with Planck constant $h_{\rm P}=6.62607015\,10^{-34}$ J s. A tiny coherent expectation is not a guarantee of a detectable classical waveform. A phase-random mixture of such displacements has zero harmonic mean but adds covariance $Q_1^2\cos[k(u_i-u_j)]/(2r_i r_j)$ between observations $i,j$. Independent phases sum these covariances, whereas locked phases add amplitudes before squaring. Dephasing the same excited mode differs physically from parking energy in a quiet reservoir. In a stationary energy eigenstate the one-point expectation is stationary by unitary evolution, while an operator connecting different energies can have oscillating two-time correlations. The classical-current result alone does not predict these for a coupled quantum body.

## Conditional massive exception

Now use [G43 §7](../bound-energy/persistent.pdf#page=7) in its own units, distance $x=r/R$, time $T=ct/R$, mass $m=m_{\rm SI}cR/\hbar$, $\Omega_0=\pi s$, $w=4\pi C\alpha$. The potential $m^2V$ **assumes** a Newtonian well. A particular $m$ makes its lowest eigenvalue $\Omega_0^2<m^2$. With normalised ground state $\psi$, $c_1=3[\psi(1)-(1-3s^2)\int_0^1 \pi x\sin(\pi x)\psi(x)dx]>0$ under the paper's restrictions. At fixed $C,s$ and sufficiently small $\beta=\sqrt{w/(3/2)}$ the two frequencies split by $\beta c_1/\Omega_0+O(\beta^2)$. The ground excess fraction is $\sin^2[(\omega_+-\omega_-)T/2]+O(\beta)$ using the **actual** split frequencies. A squared-frequency detuning $\Delta$ changes the two-level mixing weight to $4\beta^2 c_1^2/(\Delta^2+4\beta^2 c_1^2)$ by diagonalising the isolated pair, with the other modes' shifts still to be included. Both the frequency drift and damping must stay small on the exchange time. The asymptotic argument gives no such guarantee at the benchmark coupling.

A unit global fraction need not reach a local probe. Put $B=Cm^2$, $U=\sqrt{13.5/\pi}\,B^{3/2}$. [WINDOW](../bound-energy/WINDOW.md) bounds $|\psi|\le U$. Since $m^2-B^2\le\omega^2<m^2$ and $0\le m^2(1-V)\le3B$, integrating $(x^2\psi')'=x^2(m^2V-\omega^2)\psi$ gives $|\psi'|\le (3B+B^2)Ux/3$. For this bare harmonic alone the local cycle-averaged energy divided by its total energy, per dimensionless volume, is
$$
 \frac{(\omega^2+m^2V)\psi^2+|\nabla\psi|^2}{2\omega^2}
 \le U^2\frac{\omega^2+m^2+(3B+B^2)^2x^2/9}{2\omega^2}.
$$
Integrate over the physical aperture divided by $R^3$. This follows by averaging kinetic, potential and gradient energies and using the normalised eigenvalue equation. At $m\simeq\pi s$ the benchmark gives $B\simeq2.04\,10^{-34}$, $U\simeq6.03\,10^{-51}$ and a formal extent $R/B\simeq4.9\,10^{32}$ m. Even the whole shell $2<x<4$ has a bound below $10^{-98}$ of that bare line's mean energy at this mass scale. The assumed isolated well cannot be taken literally over such distances. This isolated-mode estimate neither controls the full field's local interference terms nor implies instantaneous propagation. Retarded signals require the complete spectrum.

**Open limit.** A physical second-order prediction needs a calibrated actuator, the material contact and equilibrium terms omitted by G43, self-consistent scalar and metric stresses and an instrument model. The linear waveform and its quadratic energy can be computed before that step. They do not fix the full quadratic clock drift.
