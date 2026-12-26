# If gravity is classical and noisy, what is left standing?

**Question (T05-16).** Oppenheim's "postquantum" theory keeps gravity classical and adds random noise to it. The noise makes gravitational waves, and it blurs quantum interference. Do the data leave room for it?

## The short answer

**If the noise is equally strong at every scale, the theory should make every solid give off hundreds of watts per kilogram. Cold copper gives off less than a ten-billionth of a watt.** The two disagree by a factor of about 6 x 10^12.

- LIGO, Virgo and KAGRA see no hiss of gravitational waves, so the noise must be **weak**.
- In this theory, weaker noise must disturb matter **more**, and the disturbance puts heat into it. We get at least 580 watts per kilogram, wherever each atom's mass sits within 3 angstroms of its nucleus (claim 10). A 17 kg block would make 10 kilowatts.
- **LISA Pathfinder gives a second route, with no gravitational waves.** On the same condition, its limit disagrees with cold copper by about 60, or 10^4 at 1 angstrom.
- **Interference is the direct test, and it's weaker.** In 2025 a Vienna team made [clusters of about 7,500 sodium atoms interfere with themselves](https://arxiv.org/abs/2507.21211). On the same condition, those fringes disagree with LIGO by about 640, wherever the mass sits inside the cluster (claim 8).

**The condition is the weak point.** LIGO's waves are 10^7 metres long and atoms are 10^-10. That's one strength stretched over 17 powers of ten, and the authors don't expect it. But their [published window](https://arxiv.org/abs/2605.05375) makes the same kind of leap, from molecules to LIGO. If the strength is equal at every scale, heat closes that window, on the assumptions in claim 10. So this is about a version of the theory that they already doubt. It doesn't rule out classical gravity.

**Letting the strength change with distance isn't enough by itself, if Newton's law holds inside nuclei.** Then copper should still gain at least 0.049 watts per kilogram, 5 x 10^8 times what we allow, however the noise changes (claim 11). That assumes a linear theory with no drag in the field. Nobody has tested gravity inside nuclei, so this can also be read as "gravity's pull must fade below a few picometres". It's known in substance.

![Least heat against the distance within which each atom's mass lies. At LIGO's cap the line is far above what cold copper shows until that distance reaches about 0.1 micrometres. At LISA Pathfinder's cap it's above until 0.7 nanometres.](heat.png)

**Much of this isn't ours.** The heating formula, as a sum over particles, is [Piccione's](https://arxiv.org/abs/2511.00644). The authors [wrote in 2025](https://arxiv.org/abs/2511.10738) that they expect heating "to give the most stringent bound". [2603.29230](https://arxiv.org/abs/2603.29230) had already found the original model "observationally excluded" when interference and LIGO limits "are naively combined", and Penington set LIGO against particle collisions in 2024. Heat had been used against older models of classical gravity too, in [2109.14980](https://arxiv.org/abs/2109.14980) and [2402.17844](https://arxiv.org/abs/2402.17844). In 2014 [Kafri, Milburn and Taylor](https://arxiv.org/abs/1404.3214) had argued that any gravity that can't carry quantum information heats matter at about G hbar/a^3 per kilogram, where a is the shortest distance at which Newton's law holds. What we add is the numbers: the least heat at the strength LIGO and Pathfinder allow, and the sodium calculation.

**How it was checked.** One AI worked out the heating blind, and a second tried to break it ([heating/](heating/REPORT.md)). Four AI referees attacked the sodium work, and another AI repeated it blind and got 637. Two wordings of the contrast theorem were **false** (claim 8). A [fifth referee](REFEREE-5.md) then read the whole paper cold and couldn't break either theorem. Its five fixes are in, and nobody has rechecked them. The argument that the field can't drain the heat away is that referee's own. One other AI has read it and agrees. A [sixth referee](REFEREE-6.md) read the longer paper cold. It couldn't break the numbers of any theorem, but found our friction paragraph wrong. Its eight fixes are in. **No specialist has read any of it.**

A short [draft paper](paper/note.pdf) sets out the heat and the sodium result.

## The sodium numbers

![Least noise needed by the sodium fringes under six readings, divided by the most LIGO allows. Only the readings that spread the mass over a cube the size of the grating period fall in the range LIGO allows.](window.png)

The authors' published window stays open for sodium for one reason. Their newest rule spreads the mass over the cluster's quantum wave, as wide in every direction as the grating period. We don't think the rule follows from their own equations (claim 7).

D is the noise strength in the waves, 1/alpha in [2605.05375](https://arxiv.org/abs/2605.05375). LIGO's limits come from [data to April 2025](https://arxiv.org/abs/2608.23477), for a spectrum rising as frequency cubed. Put through the formula in 2605.05375, they give D below 2.4 x 10^-67 with a uniform prior, or 8.5 x 10^-68 with a log-uniform one.

| Where the mass is taken to be | Uniform prior | Log-uniform prior |
| --- | --- | --- |
| In nuclei of about their real size (rms radius 3 fm) | Short by 10^17 | Short by 4 x 10^17 |
| In nuclei averaged over their own vibration | Short by 2 x 10^5 | Short by 5 x 10^5 |
| **Anywhere inside the cluster** | **Short by 640** | **Short by 1,850** |
| 2402.17844's rule: nucleus x spread x spread | Short by 9 x 10^7 | Short by 3 x 10^8 |
| 2203.01982's volume: size x size x spread | Short by 23 | Short by 68 |
| 2511.10738's rule as printed: spread cubed | A factor of 1.5 to 6 left | Between short by 1.9 and 2.1 left |
| The same volume, with the action's own factors | A factor of 11 left | A factor of 3.9 left |

"Short by" means that the fringes need that much more noise than LIGO allows. Only the first row follows the action exactly. The second averages over each nucleus's vibration, which the action doesn't do. The third is the least decoherence possible for any mass kept inside the cluster (Cauchy-Schwarz). We count no loss at all while the two copies overlap.

The sixth row has a range because the rule's D2 could mean the tensor noise or the scalar noise. 2605.05375 uses it both ways. The larger figure takes the noise in the potential to be four times the noise in the waves, the most allowed if beta is at most alpha/4. With only alpha at least 3 beta that ratio has no upper limit, so on that reading LIGO alone can't close the window.

"Spread" is the 133 nm grating period, as in 2511.10738. Our largest gap between the paths is 107 nm. With that and the uniform prior, the fourth row becomes short by 1.3 x 10^8, the fifth short by 29, the sixth from short by 1.25 to 3 left, and the seventh 6 left. Rows 4 and 6 include the authors' factor N^(2/3), where N is the number of atoms. The others don't.

**Why this used to say 820.** Our first version took a radius of exactly 4 nm and our own version of LIGO's limit. The experiment's supplement gives a density of 980 kg/m^3, which means 4.1 nm: that makes it 760. LIGO's limit through the published formula makes it 700, the second referee's number. Counting only the time when the two copies are clear of each other makes it 670 and covers any arrangement. Averaging over the beam's masses (143 to 197 kDa) and speeds (160 +/- 10 m/s) makes it 640.

| Change one thing | Factor |
| --- | --- |
| A uniform ball instead of any arrangement | 680 |
| All clusters at 143 kDa, or at 197 kDa | 790, or 590 |
| Density 5% lower | 610 |
| LIGO's limit with the real expansion history | 675 |
| Full positivity, beta at most alpha/4 | 720 |
| Everything that lowers it at once, or raises it | 560, or 980 |

**The range isn't an error bar.** It covers our choices. If all the missing contrast is blamed on gravity, and the experiment's stated errors are allowed for, the factor is still above about 450 in 95% of random draws.

**A check with no model of the gratings' strength.** A sine wave fitted to counts can't have a contrast above 2, because counts can't be negative. That alone caps the loss, and the contradiction is still a factor of 50. The same paper also shows fringes with a contrast of 0.66 for clusters of 0.4 to 1 MDa. Those give a factor of 140, if none is heavier than 1 MDa or faster than 170 m/s. This one is fragile: it falls to 33 if clusters reach 1.1 MDa, and vanishes by 1.2 MDa.

## Exact claims

**1. FALSE: nucleosynthesis limits this theory.** With a 1 mm cut-off at D = 10^-71, the noise makes about 10^-31 of one extra neutrino species by 200 seconds, against a limit near 0.2. It makes 64 by recombination and 3 x 10^13 times the critical density today. That is the energy in the waves. Under the rule in claim 5 the noise also leaves negative dust, and the net effect on expansion is negative.

**2. NUMERICAL: the expanding-universe sum.** The energy density obeys d(rho)/dt + 4 H rho = Q, with Q = D / (48 pi^3 G l^3) in units where c = 1. Here l is the cut-off: waves with wavenumber above 1/l aren't made. Three methods agree.

**3. The cut-off length.**
- **FALSE as first written:** "the cut-off must be longer than about 30 to 40 m". That used 2011 molecules with a quoted coherence time of 0.1 s. With their flight time it would be 11 to 17 m.
- **NUMERICAL, in the weakest reading only:** if the waves gravitate, the cut-off must be longer than about 450 to 630 m, rising to 970 to 1,370 m at LIGO's limit. The lower figure is for waves that count only through their pressure. In the other readings there's no allowed noise at all, so no cut-off helps.

**4. No one-variable cut-off works.** Take the theory's local noise, multiply all of it by the same falling function of one variable, and leave the response to matter unchanged.
- *Of p^2, the combination every observer agrees on.* **KNOWN:** [Pearle (1999)](https://arxiv.org/abs/quant-ph/9902046), section IV, for collapse models. Applied here to gravitational waves. Every wave has p^2 = 0, so the energy made is zero or infinite. Ruling out "zero" needs a further step about decoherence, which we argue but haven't proved.
- *Of wavelength.* **NUMERICAL.** Waves short enough for the interference data carry about 10^28 times too much energy.
- *Of frequency, in the frame of the microwave background.* **NUMERICAL.** We move through that frame, so a still pattern in the lab has a frequency there. The excess is at least 10^16. Boosting noise from that frame to the lab was discussed for collapse models in [1807.11450](https://arxiv.org/abs/1807.11450) and, with a different speed, [1605.01891](https://arxiv.org/abs/1605.01891).

**5. Shape noise leaves negative dust.** [2407.13820](https://arxiv.org/abs/2407.13820) found that noise in the overall scale of space leaves something like dark matter, positive on average. Noise in its shape does the opposite.
- **PROVED, for noise added to the momentum equation:** each traceless part shifts the average constraint by -2 times a trace part of the same size.
- **PROVED, at every wavelength, for the gravitational-wave part alone:** the shift is negative, with the same size at each wavelength.
- **PROVED, for uniform noise only:** with the conserved noise of 2605.05375, the sum is negative for every coupling with beta at or below alpha/4, the theory's own condition for full positivity. It changes sign at 3 alpha/10.
- With the unconserved local noise it's positive only for 3/13 < beta/alpha < 1/4. Our first wording, "negative unless beta is above 3/13 of alpha", was **FALSE** above 1/4.
- **Not settled** for the rest of the noise at finite wavelength. There the conserved noise isn't white in time, and its vector part has negative power at low frequency. Ordinary random noise can't do that.
- **Scope.** This is for noise added to the momentum equation. The full action also weights violations of the energy constraint, which we haven't included.

**6. NUMERICAL; KNOWN in outline: with mass in nuclei, the local theory is already contradicted.** The gap is about 10^17. See the table of earlier work below.

**7. PROVED, for a slow rigid body: the wave-packet volume can't come from the action.** The proof is in the next section. The authors' own [2611.38148](https://arxiv.org/abs/2611.38148) treats rigid bodies this way, with the mass density fixed around the centre-of-mass operator and no packet volume.

**8. No arrangement of the mass inside the cluster helps.**
- **PROVED for a rigid body:** whenever the two copies are clear of each other, the loss is at least that of a uniform cluster of the same mass and volume.
- **FALSE as first written, for moving parts:** "the contrast is at most its starting value times the loss, under any Hamiltonian". Take a uniform ball with a label that doesn't affect its density: up on one path, down on the other. The contrast is zero. Let one path flip its label, and the contrast rises from 0 to 0.549, for a loss exponent of 0.6. The third referee found this.
- **FALSE as next written:** the same, "if the inside starts in the same state on both paths". That isn't enough when the inside is mixed. Half the time, start the paths in step with the label up. Half the time, start them out of step with the label down. The inside is the same even mixture on both paths, but the fringes cancel. Reverse the sign of "down" on one path, and the contrast rises from 0 to 0.449, for a loss exponent of 0.8. The fourth referee found this.
- **PROVED for moving parts, in the fourth referee's wording:** the ceiling holds if the inside starts "in the same state on both paths, uncorrelated with the path". That is true here, because each pair of paths starts at the same place and nothing about the inside marks which path is which. For any other start, the trace norm of the block that links the paths takes the place of the starting contrast. The proof is in the [draft paper](paper/note.pdf).
- **NUMERICAL:** put into the real experiment, that gives the factor of 640, or 1,850 with the other prior.

**9. NUMERICAL: how much blur would ease the contradiction.** Suppose gravity itself only feels mass blurred over some distance.
- The clusters alone need a blur above about 15 nm.
- Heat in cold matter needs each atom's mass spread over a radius of at least 0.11 micrometres with LIGO's cap, or 0.7 nm with Pathfinder's. As a Gaussian width of the mass alone, LIGO's figure is 0.04 micrometres. For a Gaussian blur with noise cut off by the same function as the pull, [blur/](../blur/README.md) gives about 70 nm for its width.
- The [XENONnT X-ray limit](https://arxiv.org/abs/2506.05507) needs more than about 1 micrometre, if the noise also stays white up to X-ray frequencies.
- Force tests allow a Gaussian blur of each body up to about 37 micrometres. For a blur of the form 1/(1 + k^2 l^2) the limit is 27 micrometres in Table 11.4 of [Lee's thesis](../../fat-graviton/README.md), and 28 to 31 in our refit.

**FALSE as first written:** "Force tests allow up to about 39 micrometres for a blur of the form 1/(1 + k^2 l^2)", and "a window from about 1 to 39 micrometres survives the limits we checked". The published 38.6 covers forces that add to gravity as well as ones that weaken it, and blur only weakens it. The window also depends on the shape: 1 to 37 micrometres for a Gaussian, and none for 1/(1 + k^2 l^2).

**Blur alone isn't enough.** If the noise in waves and in still fields shares one strength at each wavelength, as in the plain theory, any blur that passes the force tests leaves the waves with at least 10^4 times too much energy, or 10^16 with LISA Pathfinder. See [blur/](../blur/README.md). One AI referee has checked those numbers, and no specialist has.

**10. Heat in solids.**
- **PROVED in writing, and checked by one AI referee; the sum over particles is KNOWN** (Piccione, 2511.00644, Section II and Table I): the loss term adds energy at hbar^2 K (alpha - beta) times the sum over particles of the squared slope of the mass density over the particle's mass. If each atom's mass stays within a of its centre, that's at least hbar^2 K (alpha - beta) (45/4 pi)/a^5 watts per kilogram, whatever the material. The words are in the [draft paper](paper/note.pdf), Theorem 1.
- **NUMERICAL:** if the noise is equally strong at every scale, LIGO's cap means at least 580 W/kg at 3 angstroms and 1.4 x 10^5 at 1 angstrom. Pathfinder's cap means 6 x 10^-9 and 1.4 x 10^-6.
- **The measurement:** a 17 kg copper stage near absolute zero leaked about 15 pW/kg in all ([2109.14980](https://arxiv.org/abs/2109.14980)). We allow 100. The original source wasn't opened.
- **The field can't carry the heat away, in the linear theory.** For matter that conserves energy and momentum, a short argument shows that the field pulls on matter exactly as in ordinary linearised general relativity, whatever alpha and beta are. One AI derived it and another read it. So the only drain is gravitational radiation. That's NUMERICAL, an order of magnitude: at 10^13 hertz it slows atoms by about 10^-19 per second at most, where holding copper at 0.01 kelvin at LIGO's cap needs at least 150. Something outside the linear theory, such as friction, could still drain it.
- **FALSE:** "a noise growth of about 640 would be enough". That's true for sodium only. Heat needs 6 x 10^12 at 3 angstroms.
- **FALSE:** "cold atoms would need about 5 x 10^10", from the blur referee's report. See [DEAD-ENDS.md](DEAD-ENDS.md).

**11. KNOWN in substance: a least heat for any noise.** Theorem 3 of the draft paper. If matter feels gravity only through a noisy classical field, linear in the matter, then the noise and the extra loss of coherence add up to at least 4 pi hbar G/k^2, whatever each does with wavelength and frequency. If nuclei have root mean square radius s, a cold solid then gains at least 0.60 hbar G/s^3 watts per kilogram, to first order in the noise.
- **It assumes** a linear theory, Newton's law down to s with no delay or drag, noise that is steady and the same everywhere and not linked to the extra loss, and a solid in a thermal state.
- **Copper,** nuclei of rms radius up to 4.4 fm: 0.049 W/kg, against the 10^-10 we allow. A gap of 5 x 10^8. The measured charge radius is 3.90 fm (quoted in [1911.08765](https://arxiv.org/abs/1911.08765)).
- **Carbon-12** lifted to its 4.44 MeV state: at least 3 x 10^-16 per second for a transition radius up to 4.5 fm, against 7 x 10^-36 allowed by [Borexino](https://arxiv.org/abs/0808.2868). A gap of 4 x 10^19. It takes the neutrons to move as the protons do. We haven't found a measured transition radius.
- **Weak points, worst first.** Nobody has tested gravity inside nuclei. Friction could hide it, but only friction in the field's own response, still growing past 10^20 hertz. Drag from anything else doesn't stop the kicks. Noise linked to the kicks would break the floor ([2611.17642](https://arxiv.org/abs/2611.17642)). The published theory has neither.
- **FALSE before:** "nuclei within 6 fm" (about 3% of real copper lies outside), and "slowing atoms by about 0.01 per second would hide copper". The sixth referee found both.
- **Credit.** [Kafri, Milburn and Taylor](https://arxiv.org/abs/1404.3214) (2014, section 4) already have the G hbar/a^3, from an approximate argument on a lattice with measurement and feedback. They get a well above 10^-13 m from a rubidium condensate, and above 10^-12 m by setting the Earth's heating against the sunlight it absorbs. Their least noise for a classical force between two bodies came first ([1311.4558](https://arxiv.org/abs/1311.4558), [1401.0946](https://arxiv.org/abs/1401.0946)). We missed all three until after the sixth referee. The exact floor is [Tilloy and Diosi's](https://arxiv.org/abs/1706.01856), the trade-off is from [2203.01982](https://arxiv.org/abs/2203.01982), and the copper limit is [Vinante and Ulbricht's](https://arxiv.org/abs/2109.14980), who had already found a cut-off of 4.6 picometres from it. The full list is in the paper. Ours is small: letting the noise depend on frequency and wavelength in any way, for a solid in a thermal state, and the carbon number.
- **Checked by** one blind derivation and two AI referees ([running/](../running/REFEREE.md), [REFEREE-6.md](REFEREE-6.md)), and by our own code. The theorem, proof, table and friction paragraph use the sixth referee's wording. Only the AI that wrote the draft has checked that.

## Why

**The calculation.** In the action of 2605.05375, mass enters the decoherence as (alpha - beta) times the squared difference between the mass densities of two paths. In this interferometer the paths start together, drift 107 nm apart and meet again, over 12 ms. Adding up the squared difference along the way gives the loss of fringe contrast. When the copies are clear of each other, that difference is twice the integral of the density squared. For a mass M inside a volume V, that integral is never less than M^2/V.

The experimenters published how much extra loss their data allow, at 95%. It's a factor of exp(-0.34). Integrating out the gravitational field only adds more loss, so we left that out.

LIGO limits alpha rather than alpha - beta. The theory needs alpha above 3 beta, which ties the two together within a factor of 1.5. 2605.05375 says in one place that the wave noise "has at present only an upper bound", and in another applies the molecule limit to it. We think the second is right, because the clusters cap alpha - beta.

**Two methods.** We also sent simulated waves through three gratings and a random potential. The fringe falls as the formula says, for a smooth ball. The spread-cubed rule predicts almost no change there, and it's off by a wide margin.

**Proof of claim 7.** The authors describe the map as a "Schur multiplier": it multiplies each matrix element of the quantum state by a number. For a rigid body that number depends only on the separation of the two positions. It's the same for every state, wide or narrow. The wave-packet rule gives a different number for a wide packet than for a narrow one, for the same two positions. A map that does that isn't linear, so it isn't this one.

The rule comes in where 2203.01982 ("Decoherence rate example") replaces the mass density, an operator, by its average in each branch before squaring it. The average of a square isn't the square of an average, and for a small body in a wide packet the difference is huge.

**Proof of claim 5.** The energy constraint contains (16 pi G / sqrt h) times [pi_ij pi^ij - (1/2) pi^2]. Ito's lemma says white noise in the momentum pi shifts its mean by the noise covariance contracted with the same form, at each point. A covariance that's the same everywhere is a sum over wavevectors, so each wavevector adds its own share.
- Each traceless part gives +1. The trace gives 1 - 3/2 = -1/2. A positive shift means that 3 H^2 / (8 pi G) is less than the matter plus wave energy, which looks like negative dust.
- The two gravitational-wave parts are traceless and have noise 1/alpha at every frequency and wavevector. That gives 2/alpha for every wavevector.
- For uniform noise, the conserved kernel has 1/alpha in all five traceless parts and 1/(alpha - 3 beta) in the trace. So the sum is 5/alpha - 1/[2(alpha - 3 beta)], which is positive when beta is below 3 alpha/10.
- At finite wavelength the vector part is multiplied by w^2/(w^2 - k^2), which is negative for w below k. The argument stops there.

This assumes the noise strength doesn't depend on the expansion rate. The referee found the 3/10. A simulation of an unevenly expanding universe confirms both signs.

## What the authors say about the volume

We've tried to be fair here. The authors have been open that this step is uncertain.

- **[2203.01982](https://arxiv.org/abs/2203.01982) (2022)** takes size x size x spread, because "we could imagine measuring the y,z directions without effecting the coherence". It also says of the dependence on the packet: "In most cases, one imagines that using a filter to create narrower wave-packets in an interference experiment is unlikely to change the decoherence rate." But the same section argues that "in general the decoherence rate can depend on the probability density", and the paper asks for the packet's volume to be taken into account. For the loss in this action, we agree with the first two.
- **[2402.17844](https://arxiv.org/abs/2402.17844) (2024)** defines the volume as "the probability density over which the mass of the particle is distributed", and uses the size of a nucleus in one direction.
- **[2511.10738](https://arxiv.org/abs/2511.10738) (2025)** moves to spread cubed. It calls the earlier choice an "unrealistic assumption", because longitudinal localisation would affect the pattern.

Their objection to the 2024 choice is right: holding a cluster to 10^-15 m, the size used in 2024, would spread its speed by more than 180 m/s. But the experiment's coherence length of 160 to 350 femtometres shows that holding it to its own size, 8 nm, would do no harm.

The 2024 paper also saw what a smaller volume would mean. Localising to nucleons "would not in principle effect the experiment and would improve the bound to match the upper bound coming from precision gravity measurements."

And the newest paper from the same group, 2611.38148 ("The entanglement condition"), needs no packet volume. For rigid bodies, "the matter distribution is fixed around the centres of mass".

The authors' [status update of 1 October 2026](https://superposer.substack.com/p/postquantum-gravity-a-status-update) says about five orders of magnitude remain open. That uses the 2011 molecules and spread cubed.

## What would keep the theory alive

1. **The noise is stronger at short distances.** This isn't enough by itself if Newton's law holds inside nuclei (claim 11). Gravity's pull would also have to fade below about 2 picometres (a Gaussian width). LIGO tests hundreds of kilometres and more, and the clusters test nanometres. The authors expect the noise to change with distance. 2605.05375 says so (quoted above), 2511.10738 lists "that the constants of the theory do not run with energy" among assumptions "unlikely to hold", and 2402.17844 suggests that the diffusion may grow at short distances. At one loop, in the gravity sector, [quadratic gravity](https://arxiv.org/abs/1403.4226) changes D by about one part in 10^66 over the 14 powers of ten between them, which is nothing. Sodium alone would need a stronger effect worth a factor of about 640. Heat needs one worth 6 x 10^12 at 3 angstroms, or 1.4 x 10^15 at 1 angstrom, spread over 16 to 17 powers of ten in distance. **This is the weakest point of our argument.**
2. **Gravity blurs mass, and something also quietens the short waves.** Blur of about 1 to 37 micrometres (Gaussian) passes the laboratory limits in claim 9, but not the wave-energy limit. It also needs one of these: gravitational waves with their own, much weaker noise at short wavelengths, noise that is weaker in travelling waves than in still fields, short waves that die within seconds, waves that don't gravitate, or noise that began only a few hundred years ago. See [blur/](../blur/README.md).
3. **Noise in waves isn't tied to noise in Newton's potential.** It is in the theory's two-constant family. Outside it, LIGO says nothing about matter. Pathfinder against heat still does, and so does claim 11.
4. **The noise hasn't been on for the whole history of the universe.** LIGO's limit weakens in proportion.
5. **The linear theory doesn't hold.** 2605.05375 calls its own bounds "preliminary" for this reason. Oppenheim also [warns](https://superposer.substack.com/p/postquantum-gravity-a-status-update) that once the field is integrated out, "you don't get Markovian or even linear evolution on the quantum system".
6. **Something drains the heat,** such as friction. To hold copper at 0.01 kelvin it would have to slow each atom at 150 per second or more at LIGO's cap, and a real solid needs far more. Against claim 11 the friction must sit in the field's own response and keep growing past 10^20 hertz.

## What would close the last window?

This matters only for sodium's weakest reading, spread cubed. If the noise is equally strong at every scale, heat in solids has already closed it.

- **LIGO.** The limit at 25 Hz has to fall from 7.5 x 10^-10 to about 7 x 10^-11. Merging black holes and neutron stars are predicted to make 6 x 10^-10 there, so they'd have to be separated out by their different spectrum. The next run alone looks unlikely to do it.
- **Heavier clusters.** 2507.21211 says that slowing clusters to about 25 m/s would let its machine test masses above a million atomic units. Fringes from such a run, with the same relative loss, would need noise 19 times above LIGO's limit even in the weakest reading, so they would close every row of the table. There is one exception: the scalar reading of the sixth row, if only alpha at least 3 beta is required. This is the better bet, and the direct test of interference. It would no longer be the sharpest test of the theory. We've written it up as a [proposed prediction](paper/prediction.toml).

## Known already, and what we add

| Paper opened | What it has | What we add |
| --- | --- | --- |
| [2603.29230v2](https://arxiv.org/abs/2603.29230), "Experimental constraints" | The model is "observationally excluded" if the two limits are "naively combined". It uses the 2024 molecule limit and LIGO's instantaneous sensitivity. | The 2025 clusters, LIGO's background search, and what each volume gives. |
| [2203.01982](https://arxiv.org/abs/2203.01982) and [2307.02557](https://arxiv.org/abs/2307.02557) | The ultra-local, non-relativistic version is "already ruled out", from table-top noise and interference. | The relativistic family, where 2605.05375 finds the theory "viable given current observational bounds". |
| [2511.10738v1](https://arxiv.org/abs/2511.10738) | Penington's argument: LIGO against a limit inferred from the LHC "leaves little apparent room". Expects heating to give the strongest bound. | A closed window without the LHC, and a number for the heating. |
| [2511.00644](https://arxiv.org/abs/2511.00644) | The heating formula as a sum over particles, and the blur shapes that heat least. | The least heat for any arrangement within a, at the strength LIGO and Pathfinder allow. |
| [1404.3214](https://arxiv.org/abs/1404.3214), section 4 | Heat of about G hbar/a^3 per kilogram for any gravity that carries only classical information. Approximate, on a lattice, for noise with no memory. | A constant for nuclei of a given size, noise with any dependence on frequency and wavelength, and the carbon number. |
| [1801.06857](https://arxiv.org/abs/1801.06857) and [2109.14980](https://arxiv.org/abs/2109.14980) | Heat in cold solids as a test of collapse models, and the measured limits. | The use on this theory. |
| [2611.38148v1](https://arxiv.org/abs/2611.38148) | Blur limited from both sides, for a related model. Leaves the sodium experiment out because it "lies outside our two-branch approximation". Treats rigid bodies with no packet volume. | The sodium calculation. |
| [1601.03672](https://arxiv.org/abs/1601.03672) | Limits on collapse models from this kind of interferometer. The theory's loss is the CSL collapse model's with no smearing length. | The link to LIGO, and a bound with no smearing length. |
| [2603.26075](https://arxiv.org/abs/2603.26075) | Treats the masses' positions as operators, as we do. Limits from LISA Pathfinder. | LIGO and interference. |
| [2605.05375v2](https://arxiv.org/abs/2605.05375), "Waves in FLRW" | The wave spectrum, LIGO's limit, and a cut-off above 100 m without cosmic expansion. | The expanding background and a data fit. |
| [2407.13820v2](https://arxiv.org/abs/2407.13820) | Positive phantom dust from scale noise. | The opposite sign for shape noise. |

**We found no earlier example** of claims 7 and 8, of the sodium experiment applied to this theory, or of the sign in claim 5. We searched arXiv, the web and the papers citing the closest ones on 26 December 2026. The terms are in [LOG.md](LOG.md). A miss is quite possible.

## Limits

- The average over the beam takes a flat spread of masses from 143 to 197 kDa and a bell curve of speeds, weighted by the paper's own fringe model. Only the third row of the table and the ball use it. The rest are for the mean cluster.
- The allowed loss, 0.34, comes from a published limit on a slightly different kind of decoherence. We assume only that the total loss of fringe is what the data limit.
- The spread of vibrating nuclei assumes a Debye temperature of 150 K, which we didn't check. Only the second row of the table uses it.
- The heat in claim 10 assumes slow matter, noise that stays white up to about 10^13 hertz, and that nothing drains it.
- The clusters are taken to be round and compact, at the density the experimenters give. A long thin cluster of the same volume would change the factor by a few per cent.
- The X-ray limit in claim 9 was derived for a collapse model with the same kind of decoherence. 2402.17844 says the full theory "does not reduce to a Lindblad equation", so that step is less safe.
- The expansion fit in claim 3 uses distances only.

## Check it

```bash
python scripts/verify.py
```

It takes about half a minute, in up to 3 processes, and needs NumPy, SciPy and SymPy.

- `scripts/heat.py`: heat in solids, and its figure. `heating/` has the blind calculation, its referee's report and their code.
- `scripts/bound.py`, `bound.csv`, `window.csv`: the sodium number, its range, the table and the figure (needs Matplotlib).
- `scripts/interference.py`: the pieces it uses, and the wave simulation.
- `paper/`: the draft paper and a proposed prediction.
- `scripts/kill_test.py`, `scripts/modes.py`, `kill_test.csv`: energy at each epoch, three ways.
- `scripts/fit.py`, `fit.csv`: the fit to today's expansion.
- `scripts/cutoffs.py`, `region.csv`, [`region.png`](region.png): the cut-off tests, in the weakest reading.
- `scripts/phantom.py`: the sign of the phantom dust.
- `REFEREE.md`, `REFEREE-2.md` to `REFEREE-6.md`, `scripts/referee*.py`: the six referees' reports, and their code.
- `blind/`: a repeat of the calculation by an AI that hadn't seen ours.

**What would change our mind.** A derivation of the wave-packet volume from the action, a reason why the couplings grow sharply at short distances, or an error in how the action's mass term applies to matter. For heat, a calculation showing that the field carries it away.
