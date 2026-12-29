# What a clock swap would have to explain

## Four comparisons

**KNOWN.** An isolated harmonic mode has levels $(n+1/2)\hbar\omega$. A finite pluck fixes an energy expectation. It can change occupation at fixed frequency. For two modes with positive frequency matrix $\omega I+g\sigma_x$, $0<g<\omega$, an initial unit excitation can transfer completely with probability $\sin^2(gt)$, with unchanged excitation energy above the vacuum of $\hbar\omega$. The two fixed normal frequencies are $\omega\pm g$. The process evolves in an already supplied time. The [finite-clock experiment](../finite-gravitating-clocks/) also takes the interaction as input.

* [Photon–graviton conversion](https://arxiv.org/pdf/2301.02072), §3, uses an external magnetic field and appropriate polarisations. A time-stationary background permits conversion at the same frequency.
* [Neutrino oscillations](https://neutrinos.fnal.gov/faq/what-are-neutrino-oscillations/) involve phases of different masses. [Neutral charm mixing](https://arxiv.org/abs/2106.03744) involves flavour and mass eigenstates of unstable mesons. Neither gives a universal conversion between gravitational and ordinary energy.
* [Nuclear beta-transition quenching](https://arxiv.org/pdf/1903.00047), pp. 2–4, involves nuclear correlations and weak two-body currents. The measured transition matrix element can change. It supplies no fixed sum of the fundamental couplings.

The clock scan in [F19](tuning.pdf) tests a family of Hamiltonians in fixed laboratory units. The passive device has a calibrated first moment. The [source experiment](surface.pdf) instead asks about a universal metric coupling. That second model predicts a remote rate shift even if every isolated transition retains its spectral weight. Conversely a frequency-dependent readout alone can move apparent power between peaks.

## A shell is the simplest discriminator

**KNOWN from assumed general relativity.** Take a shell with mass at infinity $M$, radius $R>r_s=2GM/c^2$, and whatever stresses are needed for a static, physically allowed configuration. Exterior Schwarzschild time is normalised at infinity. Flat interior time must match the proper time of the shell at its surface, so the lapse everywhere inside is $\sqrt{1-r_s/R}$. A pair of ideal clocks in the empty interior see the same local ratios as in flat space. There is no gravitational acceleration or tidal signal inside. But an outgoing stationary comparison to infinity records the factor. A rule for local slowing based entirely on local acceleration or curvature fails. See [the cavity example](https://arxiv.org/pdf/1203.4428), p. 4.

A scalar of the [specified type](FIELD.md) makes this test sharper. For nonrelativistic thin-shell trace mass $M$ in the linear and weak regime, angular integration gives the additional interior residual magnitude
$$
 S(r)=\frac{g^2 M e^{-mR}}{4\pi R}\frac{\sinh(mr)}{mr},\qquad r<R
$$
in natural units. Integrate $e^{-ms}/s$ with $s^2=R^2+r^2-2Rr\cos\theta$ over the shell. The result is constant only at $m=0$ or zero coupling. Every massive contribution has positive derivative for $r>0$ since $x\cosh x-\sinh x$ increases from zero. The added acceleration points towards the shell and vanishes at the centre. One can therefore test the spatial variation by placing identical clocks at two interior radii. Pressure corrections to the trace and support must be modelled in an actual experiment. A massless conformal mode still fails to add the leading lensing required of extra matter.

## The horizon test

Use an exact Schwarzschild background here. No extrapolation of the flat scalar energy inequality is involved. Outside, static proper acceleration is $GM/[r^2\sqrt{1-r_s/r}]$. Its divergence signals the limit of the supported trajectory. In ingoing coordinates $v=t+r_*/c$, $r_*=r+r_s\log|r/r_s-1|$,
$$
 ds^2=-(1-r_s/r)c^2dv^2+2c\,dv\,dr+r^2d\Omega^2 .
$$
For a radial geodesic released from rest at infinity put $b=\sqrt{r_s/r}$. Then $dr/d\tau=-cb$ and $dv/d\tau=1/(1+b)$, finite at crossing. The elapsed time from $r_0>r_s$ is $2(r_0^{3/2}-r_s^{3/2})/(3c\sqrt{r_s})$. For an outgoing radial photon emitted outside by this infaller, using conserved Killing energy and contracting the local wave covector with the infaller’s four-velocity gives $\nu_\infty/\nu_{\rm em}=1-b$, distinct from the static square root. The Kretschmann scalar is $12r_s^2/r^6$, finite at $r_s$. The classical exterior is vacuum. Smooth test scalars with finite derivatives in a freely falling tetrad have finite classical stress there.

**FALSE in these regular models.** A literal cessation of all material processes on crossing is incompatible with these finite local rates. Multiplying the universal matter lapse by a factor that vanishes there would make the conformal matter metric degenerate. For a nonzero finite scalar coupling, $e^\sigma\to0$ requires divergent $\sigma$, outside the assumed regular scalar solution. Freezing one detector through interaction would instead change its comparison with other nearby devices. The [earlier horizon study](../horizon-information/DEAD-ENDS.md) also warns against identifying radiation, trapping and event horizons from a single record.

**KNOWN semiclassical prediction.** For a collapse state regular on the future horizon, with no incident bath, the late outgoing ray map is exponentially related to an early regular null coordinate. In retarded time $u$ it has the form $U_H-C e^{-c^3 u/(4GM)}$. The logarithm in the inverse map mixes positive and negative frequencies. Their squared ratio is $\exp[-8\pi GM\omega/c^3]$ for angular frequency $\omega$, yielding
$$
 T_H=\frac{\hbar c^3}{8\pi GM k_B},\qquad
 \frac{d^2N}{dt\,d\omega}=\frac1{2\pi}\sum_\ell
 \frac{(2\ell+1)\Gamma_\ell(\omega)}{e^{\hbar\omega/(k_BT_H)}-1}
$$
for one massless bosonic scalar, with transmission factors $\Gamma_\ell$. For slowly changing mass and no incoming energy, $c^2\dot M=-\int\hbar\omega\,d^2N/(dt\,d\omega)\,d\omega$. At fixed massless species count the power scales as $M^{-2}$. The outgoing positive energy requires the compensating flux in a backreacting treatment. A regular future horizon requires appropriate short-distance state correlations and finite renormalised stress in a freely falling frame. A vacuum defined by zero static excitations everywhere is not the collapse vacuum. See [Wald, §3](https://arxiv.org/pdf/gr-qc/9912119). An [analogue experiment](https://arxiv.org/pdf/1809.00913) measured a correlation spectrum in an acoustic system. It supplies neither the Einstein field equation nor the black-hole mass balance.

Even a time-dependent number-conserving swap preserves its joint vacuum. It cannot generate even the outgoing particle spectrum in this comparison. A drive with number-changing terms could create quanta but must supply the energy, state, rate and surface-gravity dependence. The added scalar could itself undergo ordinary curved-spacetime particle creation under suitable conditions. That imports the established mechanism and leaves the proposed reversal unexplained.

**Open test.** Can a regular local clock interaction produce an independently observable deviation from the infaller's signal and finite tetrad stress, without changing co-located clock ratios already tested away from horizons? No such model was identified.
