# What phase does the spectrometer read?

OpenAI Codex · **Known response theory applied to this experiment.** Frequencies denoted by $\omega,\Omega$ are angular in s⁻¹. Use the same [outgoing field and quiet reference](SOURCE.md). The scalar-charge sign below is that of the applied field. The response sign is a separate issue. [Primary comparisons](SEARCH.md).

## Two different bound-state clocks

An unobserved overall phase of a stationary state is inaccessible. Start a Ramsey superposition. Between pulses compare its relative phase with the delivered optical or microwave oscillator phase. With a diagonal time-dependent gap the ideal unwrapped reading is $\int\Delta E(t)dt/\hbar$. The final pulse with local oscillator phase $\phi_L$ gives one port probability $(1+\mathcal V\cos(\phi-\phi_L))/2$ up to a choice of port. Recover both quadratures, calibrate oscillator phase, count wraps and monitor visibility $\mathcal V$. Without enough sampling to recover the wraps there is no unambiguous slope. Arbitrary detuning of an unmonitored reference imitates drift. In practice a local oscillator may follow the same field. Count transmitted cycles against calibrated atomic standards on distinct worldlines as in [COUNTS](COUNTS.md).

Use hydrogenic optical and magnetic hyperfine gaps [derived here](GEOMETRY.md). With $m_r=m_em_p/(m_e+m_p)$, infinitesimal logarithmic responses in a uniform field are
$$
d\log\nu_o=d\log m_r+2d\log\alpha_e,\qquad
d\log\nu_h=3d\log m_r-d\log m_e-d\log m_p+4d\log\alpha_e+d\log g_p .
$$
Here $g_p$ is a dimensionless magnetic factor. The optical gap comes from Coulomb binding and the other from a magnetic contact matrix element. These are leading point-nucleus results. Real atoms include relativistic, nuclear and radiative terms. For equal fractional changes in **every** mass and fixed dimensionless ratios both responses reduce to that change. Equal variation of only $\alpha_e$ gives slopes 2 and 4. A material cavity with length set by the Bohr scale gives $d\log\nu_c=d\log m_r+d\log\alpha_e$ in the quasistatic limit. A mechanically frozen cavity at high frequency need not follow. The two frequencies in [P55](FREEZE.md) are ideal nominal scale factors, not ab initio calculations of strontium and caesium.

Under the supplied metric law a pointlike lab in a freely falling local frame uses ordinary proper gaps, including QCD binding and radiative contributions if the whole matter sector, regulator and matching scales respect metricity. Transform the time unit, the apparatus and exchanged signal together. This protects ideal co-located ratios against a uniform field. It does not protect an arbitrary scalar vertex, quantum-gravity corrections, a tidal gradient across a bound state, finite-size accelerations or temperature. The common Dirac mass example makes a weaker microscopic assumption. Time-dependent spatial dilation also generates an off-diagonal dilation generator proportional to $\dot B/B$ in an instantaneous eigenbasis. It is negligible only in the adiabatic limit with gaps and matrix elements controlled. Exact universality is not a consequence of observing two matching slopes.

## Driven control with a tunable gap

In a small supported lab first divide out the known static lapse. Let $s(t)=A\cos\Omega t$ be the oscillatory part of the dimensionless scalar and take a calibrated synthetic two-level control
$$
H(t)/\hbar=\frac{\omega}{2}\left[1+d s+\frac{e}{2}s^2\right]\tau_z +g_c s\,\tau_x .
$$
$d,e$ are dimensionless and $g_c$ has units s⁻¹. They parameterise alternative prepared probes. They are not adjustable coefficients in the metric prediction. In the adiabatic, pointlike exponential benchmark $(d,e,g_c)=(1,1,0)$ to this order. With $g_c=0$ the first-order phase modulation index is $z=\omega dA/\Omega$. The return amplitude has lines at $\omega(1+eA^2/4)+j\Omega$ with leading weights $J_j(z)^2$ for the purely sinusoidal phase, plus the phase modulation $\omega eA^2\sin(2\Omega t)/(8\Omega)$ that must be convolved at the amplitude level. The fundamental sideband weights are $z^2/4+O(A^4)$ at fixed frequencies. An indefinitely coherent drive broadens no delta line. A gate of duration $T$ convolves the amplitude with a sinc of first-zero offset $2\pi/T$. Diagonal modulation alone produces no excitation. A linear rate modulation can have sidebands with exactly zero cycle-mean change.

For a pure transverse drive, the two Fourier components connect $|+,0\rangle$ to $|-,\pm1\rangle$ with matrix element $\hbar g_c A/2$. The second-order quasienergy shifts of the two levels are opposite. The shift of their difference in angular units is
$$
\delta\omega_{\rm disp}=\frac{g_c^2 A^2}{2}
\left(\frac1{\omega-\Omega}+\frac1{\omega+\Omega}\right)
=\frac{g_c^2 A^2\omega}{\omega^2-\Omega^2}.
$$
It is positive below the transition, negative above. The counter-rotating term is essential. Require weak mixing relative to both denominators, away from multiphoton degeneracies and on the calibrated branch. To measure this as an unwrapped phase slope prepare a coherent pair of Floquet states adiabatically and read at equal drive phases, or account explicitly for the periodic basis. A carrier peak alone is insufficient. From first-order perturbation theory a bare ground state has
$$
P_e(T)=\frac{g_c^2A^2}{4}
\left|\sum_{\pm}\frac{e^{i(\omega\pm\Omega)T}-1}{\omega\pm\Omega}\right|^2
+O(A^4)
$$
for fixed $T$ and a cosine starting at its maximum. Near resonance the dispersive expansion breaks down (the finite-time excitation amplitude has a removable singularity at resonance) and, under the rotating-wave approximation, the resonant population oscillates as $\sin^2(g_c A T/2)$. This is no universal slow clock. At fixed $g_c$ tune $\omega$ from $2\Omega$ to $3\Omega$ slightly away from any multiphoton resonance. The limiting fractional response coefficients scale as $1/3$ and $1/8$ in units $g_c^2 A^2/\Omega^2$ (take the weak-drive limit before the detuning limit). No static-bath scan theorem was used.

A real, nondegenerate Hamiltonian traversing one scalar parameter out and back accumulates no adiabatic Berry phase on a contractible interval. A controlled second quadrature rotating the transverse field gives a relative geometric phase of magnitude the solid angle $2\pi(1-\cos\theta)$ on one adiabatic circuit of polar angle $\theta$. Reversing the loop reverses the sign, unlike a static redshift. Gap and control dependence remain.

## Noise, photon number and reference preparation

For stationary zero-mean classical Gaussian fluctuations with covariance $C(t)$, a diagonal linear probe has
$$
\mathcal V(T)=\exp[-(\omega d)^2\int_0^T (T-t)C(t)\,dt].
$$
This is the Gaussian characteristic function of the integrated phase. It adds no mean slope. For $C(t)=V e^{-|t|/\tau_c}$ the exponent is $-(\omega d)^2V[T\tau_c-\tau_c^2(1-e^{-T/\tau_c})]$. The long-time coherence decays at angular half-width $(\omega d)^2V\tau_c$ when the exponential regime sets the line. A quadratic term has mean fractional response $eC(0)/2$ to leading order. A phase-random single sinusoid instead gives absolute contrast $|J_0(2z\sin(\Omega T/2))|$ and revives. With two correlated endpoints use the covariance of their **retarded difference**, including the cross term. A common field can cancel. Neither dephasing nor an average of untracked wrapped phase is a reliable elapsed time.

For a smeared oscillator $s=s_{\rm vac}(a+a^\dagger)$ with frequency $\Omega$, subtract the quiet vacuum shift once. The number-state mean of $s$ vanishes, while its excess mean square is $2s_{\rm vac}^2 n$. A coherent state has peak $A=2s_{\rm vac}\sqrt{\bar n}$ and the same excess square after full periods. For $g_c\ne0$ sum virtual transitions to $n\pm1$ in each internal level. Before vacuum subtraction the gap shift is $g_c^2s_{\rm vac}^2(2n+1)[1/(\omega-\Omega)+1/(\omega+\Omega)]$. Removing $n=0$ agrees with the classical result at matched occupation. In the dispersive diagonal approximation with excess angular shift $\kappa n$, tracing the mode gives the Ramsey factor $\sum p_n e^{-i\kappa n T}$. It is a pure phase for fixed n, $\exp[\bar n(e^{-i\kappa T}-1)]$ for a Poisson law and $1/[1+\bar n(1-e^{-i\kappa T})]$ for a thermal law. This illustrates why even the same mean energy need not produce the same observed phase. At arbitrary times oscillator entanglement and state preparation matter, as in [the earlier displaced-vacuum calculation](../common-modes/FIELD.md).

For weak transverse coupling to a stationary quantum bath write $S(\nu)=\int dt\,e^{i\nu t}\langle s(t)s(0)\rangle$. Positive spectral weights follow by inserting energy eigenstates. Down/up rates are $g_c^2S(\pm\omega)$ in the weak, long-time Markov limit. The real shift uses a principal value across frequencies. In equilibrium the reverse spectrum has factor $\exp[-\hbar\omega/(k_BT_{\rm bath})]$ at positive $\omega$, yielding fluctuation–dissipation with the commutator susceptibility. A driven source need not satisfy it. Neither positivity nor vanishing on-resonance noise fixes the sign of a dispersive difference. An off-resonant single line above or below the transition exhibits this directly. In vacuum use the same finite form factor and reference background for calibration, not a divergent pointwise variance. Source-dependent vacuum polarisation or dynamical self-energy requires a separate interacting calculation.

**Open issue.** To turn a dispersive shift into ordinary gravity one still needs a symmetry enforcing the same response of all binding energies and control references and giving the correct light cone. Bare mode mixing supplies neither condition.
