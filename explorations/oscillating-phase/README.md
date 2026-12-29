# Can vibration account for gravitational time dilation?

**Decision · D257 · 29 December 2026.** A field can change the phase of a clock without draining it. The mechanism tested here fails as the origin of ordinary gravitational redshift. Even granting the right sign and universal clock response, a large class of local measurements of wave power fails a three-radius test. A separate calculation gives an observable signature of a pulse in a theory with gravity already present. The flat-space alternative recovers a limited scalar geometry and misses gravitational light bending.

[Five-page working paper](counts.pdf) · [Proof at finite radii](TAIL.md) · [Exclusion and counterexamples](ATTACK.md) · [Reproduce both forecasts](REPLAY.md) · [Internal review](REVIEW.md)

Andrew Ward asked whether relative phase could explain clock slowing and whether the same microscopic laws would require a common geometry (paraphrase). OpenAI Codex agents conducted this investigation. No specialist has checked it. No new observational data were used.

## Follow one pluck

Use [the G43 acoustic mode](SOURCE.md) with free surface. Put 0.75 mJ into a quiet internal reservoir or the 25 kHz radial mode of a 10 kg, 0.1 m sphere. The sound speed is 5 km/s, the initial surface speed 0.01 m/s. Compare calibrated cycles between the same two outgoing light fronts, positive when the outer clock runs faster. Match total energy including binding, use test labs, and keep the entire source inside the inner radius. [Counts, GR, path, frames and reunion](COUNTS.md) and [measured backgrounds](TEST.md) specify the controls. In GR the vacuum exterior under these hypotheses is Schwarzschild in both preparations. Even a perfect measurement sees no change in the exterior gravitational redshift.

Now take a massless scalar with trace coupling, no incident wave and matter metric $e^{2\sigma}g$. Use SI, $G_*=6.67430\times10^{-11}$ m³ kg⁻¹ s⁻², $\alpha=10^{-6}$, $\mu=G_*M/c^2$ and $u=ct-r$ to leading order. The edge of the vibrating sphere cancels the bulk density monopole at zero wave number. Pressure and the finite light travel time across the source both contribute to the first nonzero harmonic. With $s=c_s/c$, $k=\pi s/R_s$, $R_s=0.1$ m and $v=0.01$ m/s, the post-front coefficient is
$$
 \sigma=\frac{-\alpha\mu+Q(u)}{r},\qquad
 Q=Q_1\sin(ku),\quad
 Q_1=-\frac{3\alpha\mu v}{R_s c k}\frac{2s^2}{1-s^2}\operatorname{sinc}(kR_s)
 =-7.89031\times10^{-48}\ {\rm m}.
$$
The outgoing luminosity is $3.10\times10^{-43}$ W on the harmonic plateau. The initial transient is a separate cost. The local mean wave energy per unit log radius at 0.2 m is only $1.26\times10^{-41}$ of the initial pluck energy. A stationary eigenstate can have a fluctuating field operator with a time-independent mean. The specified acoustic signal vanishes in the quiet state.

For the universal benchmark the atomic phase is $2\pi\nu_i\int e^\sigma d\tau_g$ for a proper frequency $\nu_i$. A comparison first integrates, then divides. [Electronic, hyperfine and controlled transitions](CLOCKS.md) and a [finite atomic response check](DEVICE.md) show how much this assumption buys. At $a=0.2$ m, $b=0.4$ m, write $H_j=a^{-j}-b^{-j}$. The harmonic is the increment in the outer/inner log count slope measured in short bins. The last row isolates one term by holding the mean field, lapse and Einstein radii fixed over whole cycles.

| Contribution | Formula | Dimensionless |
|---|---|---:|
| Quiet tensor redshift | $\mu H_1$ | $+1.85654\times10^{-26}$ |
| Quiet scalar contribution at fixed bare coupling | $\alpha\mu H_1$ | $+1.85654\times10^{-32}$ |
| Coefficient of the sine on the link | $-Q_1 H_1$ | $+1.97258\times10^{-47}$ |
| Direct mean from the exponential | $-Q_1^2 H_2/4$ | $-2.91830\times10^{-94}$ |

The entire static first-order answer uses the measured $G_{\rm cav}=G_*(1+\alpha)$. Adding the second row again to a Cavendish prediction would double count it. The last row favours the **inner** clock. It is not a prediction of the total preparation difference. In particular, a nonlinear change in mean charge, launch stresses and an imperfect trajectory can dominate it.

**Force and light with the same parameters.** In the leading slow-body, linear-field approximation, $\Phi/c^2=-\mu/r+\sigma$ and $\Psi/c^2=-\mu/r-\sigma$. Differentiation at fixed $t$ gives outward acceleration
$$
 a_r=-\frac{G_*M(1+\alpha)}{r^2}
       +c^2\left(\frac{Q'}r+\frac Q{r^2}\right).
$$
The static inward components at $a$ are $1.668575\times10^{-8}$ and $1.668575\times10^{-14}$ m/s². The oscillatory force has a phase as well as an amplitude. This instantaneous law alone cannot determine the mean trajectory. For vacuum geometric optics the scalar cancels from $\Phi+\Psi$. For impact distance $p=0.15$ m the leading distant-ray deflection is $4\mu/p=1.9803\times10^{-25}$ rad. The one-way static excess time for distant endpoints is $(2\mu/c)\log(4r_1r_2/p^2)$ in the same approximation. The scalar stress still gravitates at higher order. The spherical calculation keeps it through the order needed for the counts.

[The separate microscopic model](GEOMETRY.md) starts on a fixed Lorentz background with Maxwell waves and two particle masses scaling together. The same scalar interaction $G_s=\alpha G_*$ gives the scalar part above, including its source sign from a positive kinetic term and its inverse radius from the static Green function. In the ideal scale limit, bound levels, rods and centres of mass admit a conformal description. The common mass scaling and prior causal cone are inputs. The scalar gives zero leading light bending and Shapiro delay even though it attracts. Increasing its strength to fit free fall would leave both failures. A force from averaged rapid motion also differs from the gradient of the supported-clock average. No independent field equations for a realistic tensor geometry emerged.

## What three clocks add

1. **A distance test.** For outgoing or evanescent free Klein–Gordon fields in flat three-space, take a nonnegative quadratic slowdown with the same response everywhere, diagonal in mass and frequency. Use a full angular mean and a stationary expectation or complete signal integral. At $r,2r,4r$ the first drop in slowdown is at least **four** times the second. A Newtonian clock law requires **two**. This includes multipoles, arbitrary coherence within each block and positive spectral continua. To imitate both differences requires a local correction of at least 20% somewhere relative to this slowdown. The [proof](ATTACK.md) gives equality cases. A coherent cross term between different masses evades it. The optimal two-monopole visibility for matching the differences is $3\sqrt{2}/19$. A short gate or just one direction can also defeat the bound.
2. **A preparation test.** At fixed radii $a,2a,4a$ form $D=\log[(N_1/\nu_1)(N_3/\nu_3)^2/(N_2/\nu_2)^3]$. Subtract quiet and average two opposite drives. For a weak, exactly reversed leading history with zero mean on the gate, the result through second weak order is $3\operatorname{Var}(Q)/(16a^2)$ at fixed Einstein radius and three times this at fixed physical circumference. Short samples on the first link predict the variance. Reserve the third clock for the test. [At finite radii](TAIL.md) a single drive retains a curvature contribution even after the pulse. [At large radius](COUNTS.md) a different expansion exhibits the mass-loss correction.
3. **Why the qualifications matter.** Inserting only the sinusoid above gives $1.46\times10^{-94}$ and $4.38\times10^{-94}$ for the two even contributions. The weak-field expansion holds the source history shape fixed. Reversing a material velocity need not reverse its entire leading gravitational waveform. Terms even in velocity can be first order in the gravitational coupling. Neither the error bound nor a material calibration justifies resolving those tiny pieces in the lab. The two support rules specify different motions. Merely changing units or conformal frame leaves all counts invariant.

## Limits of the exclusion

For a local analytic response $L(z)$ with third derivative bounded by $K$ over the excursion, a zero-mean perturbation of amplitude at most $A$ contributes $L''(0)\langle z^2\rangle/2$ with error at most $KA^3/6$. A line $a_j\cos(\omega_j t+\phi_j)$ leaks at most $2|a_j|/(|\omega_j|T)$ into the mean over time $T$. Apply the same bound to sum and difference frequencies in products, retaining zero frequencies exactly. Thus a low-frequency continuum or unresolved beating can invalidate a purported steady average. In the simple outgoing monopole $A\propto M/r$ at fixed fractional excitation and profile, the quadratic term scales as $M^2/r^2$. Changing source size changes the form factor. For separated sources the square contains pair terms proportional to $\cos(\Delta\phi_{ij})/(r_i r_j)$, with phases including propagation. Independent cells of fixed mass give a sum proportional to $M/r^2$ far away. A finite coherence length changes the cell weight. The angular proof needs no cell model.

A rectifier $|z|$ can recover the radial power for a coherent wave but depends on phase correlations under composition and vanishes in a quiet body. A bound mode in an external well, nonlocal detector, generated static source or sign-indefinite susceptibility also lies outside the proof. For example solving a Poisson equation sourced by time-averaged excitation energy gives a $1/r$ component, with charge proportional to that energy. Making charge track total mass requires a new source law. The ordinary gravitational contribution of the same energy was already counted. A universal and observationally equivalent rewriting of GR would have no distinguishing clock experiment.

## What is worth doing next?

The [two public predictions](REPLAY.md) passed synthetic tests, with a failed numerical refinement preserved. [Earlier work](PREDECESSORS.md), [primary sources](PRIOR.md), [geometry sources](GEOMETRY-SEARCH.md), [closest equations](SEARCH.md) and [final search](FINAL-SEARCH.md) narrow the candidate contribution to the operational comparisons and bounds. Priority remains open.

The direct modulation is about $3.9\times10^{26}$ times below even a published long-integration clock uncertainty, before allowing for the required bandwidth. The best indirect test here compares solar-conjunction light time with independently fitted orbital mass. [The experiment and its limitations](TEST.md) quantify a 27.31 ps deficit for the chosen coupling. A measurement could reject that coupling. Establishing the origin of ordinary redshift would require a parameter-linked signal, adequate sensitivity and independent microscopic laws that also pass quiet-source, force and light tests.

**Open question D258.** Can finite two-way links and calibrated accelerometers bound the motion that mimics the three-clock residual, without already knowing the field?
