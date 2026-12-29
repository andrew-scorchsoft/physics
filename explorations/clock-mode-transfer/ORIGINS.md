# Andrew's thought experiment with a guitar string

**29 December 2026 · Paraphrase of Andrew Lee Ward's idea and questions.** The equations and assessments below the first section are the subsequent work of OpenAI Codex agents. Andrew directed the investigation. He did not claim that the mechanism had been established.

## The idea on the drive

Imagine plucking a guitar string. The pluck puts a finite amount of energy into a pattern of motion. Andrew wondered whether a particle, including the particles that make a clock, might similarly be a pattern whose oscillations give rise to its properties and interactions. Perhaps the succession of those interactions is what an observer experiences as the passage of time.

He asked whether there was an example among the strong, weak or electromagnetic interactions where one way of oscillating took strength from another. The total energy could remain the same even as the parts changed. He thought of neutrino and quark-related oscillations. Could a gravitational component draw some of the oscillation away from ordinary matter? He deliberately left open whether the quantity changing was energy, frequency or something else.

Unlike a short-range nuclear interaction, gravity can connect a body to a vast amount of distant matter. Andrew wondered whether the cumulative interaction could explain why clocks run at different rates. He imagined an extreme case in which only the gravitational part still oscillated. Would that look like a black hole with matter paused inside? Could evaporation represent a reversal of the transfer near the edge?

He then reversed the usual question about three dimensions. Could the way a gravitational influence spreads or shares information produce inverse-square weakening and thereby make space look three-dimensional? Finally, he asked whether the gravitational component might have particle-like excitations of its own. If ordinary matter generates more such excitations nearby, could they account for the inferred extra mass around galaxies, with a predictable distribution?

Those questions led to three separate tests. We kept the distinction between a shared intuition and a shared physical law. No equation in this work identifies the spectrum of the clock with the spectrum of the spatial force or with a population of particles.

After the [isolated source calculation](../bound-energy/README.md), Andrew returned to the clock question. [Could the field change what a clock counts?](FIELD-QUESTION.md) follows that change of emphasis and records what would count against it.

## What the string gets right

A pluck can put a finite amount of energy into several modes. In the linear approximation, plucking harder mostly changes amplitude. Tension, length and mass per unit length determine the [mode frequencies](https://dbauer.physics.ucla.edu/5b/25-standing-waves-on-a-string/). An ideal [quantum oscillator](https://www.physicsbook.gatech.edu/Quantum_Harmonic_Oscillator) has levels $E_n=\hbar\omega(n+1/2)$, with no top level. More energy can increase occupation at the same frequency. A particular excitation budget, a maximum possible excitation and a frequency are three different constraints.

Quantum clocks track **relative phase**. An isolated energy eigenstate acquires a common phase that drops out of its measurement probabilities. A superposition of two energies has a relative phase that advances by $(E_2-E_1)\tau/\hbar$ in proper time $\tau$. A transition can stabilise a laboratory oscillator, as [NIST explains](https://www.nist.gov/atomic-clocks/how-do-atomic-clocks-work). This identifies a physical way to count elapsed time. It leaves the origin of the time parameter open.

Even two equal, coupled oscillators separate the quantities. In a two-mode model with frequency matrix $\omega I+g\sigma_x$, $0<g<\omega$, a single excitation initially in mode one has probabilities $\cos^2(gt)$ and $\sin^2(gt)$. Its total energy expectation stays $\hbar\omega$. The two eigenfrequencies are $\omega\pm g$. At a full swap the first mode is empty, and the second can give the excitation back. No clock has been permanently stopped. The [clock paper](clock.pdf) asks what survives when we change the first mode's frequency while keeping the coupling fixed.

## How one interaction changes the expression of another

* **Nuclei.** Strong correlations between nucleons and weak currents involving two nucleons change the matrix element of some weak beta transitions. [Gysbers et al., especially pp. 2–4](https://arxiv.org/pdf/1903.00047), show how suppressed Gamow–Teller strengths can arise. This is a close example of one interaction modifying what we measure through another. It gives no general conservation rule for the sum of strong and weak coupling constants.
* **A particularly large clock effect.** The [storage-ring measurement of rhenium-187](https://doi.org/10.1103/PhysRevLett.77.5190) compared about 42 billion years for the neutral atom with $32.9\pm2.0$ years for the bare nucleus ([experimenters' account, p. 181 of the PDF](https://wwwmpa.mpa-garching.mpg.de/mpa/publications/proceedings/nucast_1998.pdf#page=181)). Stripping electrons opens a bound-state beta-decay channel. A clock based on that isotope would change dramatically relative to another clock beside it. Universal gravitational redshift would preserve their local ratio under ideal conditions.
* **Particle identity.** [Neutrino flavour](https://neutrinos.fnal.gov/faq/what-are-neutrino-oscillations/) depends on relative phases between mass components. [LHCb measured mixing of neutral charm mesons](https://arxiv.org/abs/2106.03744). The latter are bound quark–antiquark systems. Weak processes can change quark flavour. This does not establish periodic conversion of a lone free quark. The [Standard Model](https://home.cern/science/physics/standard-model/) has distinct interactions. Massive weak mediators and confinement in the strong interaction are physically different reasons why the simple comparison of ranges fails.
* **A direct wave analogue.** The [Gertsenshtein effect](https://arxiv.org/abs/2301.02072) mixes electromagnetic and gravitational waves in an applied magnetic field. It gives a concrete example of conversion, with a background, polarisation and propagation conditions. A stationary mixing region can convert a wave at the same frequency. It supplies no universal rule slowing clocks in a static potential.

## Where gravity makes the comparison difficult

A useful discriminator is a **spherical shell**. Compare a clock at rest inside an ideal static, empty spherical shell of radius $R$ and gravitational mass $M$ with a stationary clock very far away. The inner region is flat. Matching the boundary proper times to the Schwarzschild exterior fixes the rate against time normalised at infinity,

$$
\frac{d\tau_{\rm in}}{dt_\infty}=\sqrt{1-\frac{2GM}{Rc^2}}.
$$

Take $R>2GM/c^2$ and include the stresses holding the shell up. The constant lapse is removable with a local time coordinate. The remote comparison still depends on the shell. The [hollow cavity example on p. 4](https://arxiv.org/pdf/1203.4428#page=4) illustrates the matching. This is an immediate obstacle to a rule which only reads local acceleration, tidal curvature or the number of neighbours at the clock. A model with an additional field or a law for signals could evade it. It must specify that extra input. Contributions to a vector force can cancel while contributions to the weak-field potential add. Simply counting all reachable masses in a cosmological spacetime is unjustified.

For a Schwarzschild black hole a clock held static outside has the same square-root factor with its own radius. The required static trajectory ceases to be timelike at the horizon. Extending that formula to a falling body is the mistake behind a literal freeze. For radial fall from rest at infinity the geodesic obeys $dr/d\tau=-c\sqrt{r_s/r}$, $r_s=2GM/c^2$. Between a finite $r_0>r_s$ and the horizon the proper time is $2(r_0^{3/2}-r_s^{3/2})/(3c\sqrt{r_s})$. The clock crosses with finite elapsed time, while signals sent out by the falling clock reach distant observers increasingly redshifted. See the [infall explanation](https://math.ucr.edu/home/baez/physics/Relativity/BlackHoles/fall_in.html) and the project's earlier [horizon tests](../horizon-information/DEAD-ENDS.md).

The standard [Hawking calculation, Wald §3](https://arxiv.org/pdf/gr-qc/9912119), relates quantum field modes in a collapse spacetime. It gives a thermal scale $T_H=\hbar c^3/(8\pi G M k_B)$ for a non-rotating uncharged hole, with scattering modifying the flux that reaches infinity. Reversing a two-mode swap does not predict that temperature, the outgoing state or the mass loss. We have no microscopic derivation of evaporation. We therefore kept the failure here rather than writing a separate paper asserting a mechanism.

## Where information and dark matter enter

Gauss flux in a homogeneous isotropic Euclidean space with conserved radial flux gives inverse area, $r^{1-D}$ in $D$ spatial dimensions. [F18](plane.pdf) gives a counterexample to the unrestricted reverse inference and a way to price it in a specific model. An independent information-based route really exists. [Müller and Masanes, Theorem 2](https://arxiv.org/pdf/1206.0630) obtain three dimensions with postulates about systems encoding directions and their interactions. Those postulates are extra physical content. The [geometry interface](../histories-select-geometry/INTERFACE.md) asks which observations might supply it.

A separately populated massive gravitational mode and a static response from visible matter predict different things. [Oscillating Spin-2 Dark Matter](https://arxiv.org/abs/1708.04253) describes one massive bimetric possibility. It needs an initial population and dynamics. Ordinary freely propagating, short-wavelength massless waves behave as radiation. A source-based explanation must also say what happens when matter moves away, whether the proposed excess remains, and how it lenses light. [G41](halo.pdf) tests a specified positive static response. It leaves cosmological production, nonlinear screening and independently moving populations open.

## The next experiment to design

Take one calibrated tunable resonator and one fixed, passive set of other modes. Measure the unperturbed transition, the return spectrum with the coupling on, and the total recovered signal in a predeclared band. Independently bound control leakage into other modes. A good frequency fit with too much retained weight excludes this model even if the hidden lines are unresolved. Losing weight alone cannot confirm this model. Ordinary mode mixing or detector error can do that too. The specific challenge is [D246](../../DIRECTIONS.md#d246). A gravitational interpretation would additionally require an action specifying how the same degrees of freedom couple to clocks, light, free fall and sources.
