# If gravity is classical and noisy, what is left standing?

**Question (T05-16).** Oppenheim's "postquantum" theory keeps gravity classical and adds random noise to it. The noise makes gravitational waves, and it blurs quantum interference. Do the data leave room for it?

## The short answer

**Two experiments squeeze the theory from opposite sides, and on the plain reading of its equations they've already crossed.**

- LIGO, Virgo and KAGRA see no hiss of gravitational waves, so the noise must be **weak**.
- In 2025 a Vienna team made [clusters of about 7,500 sodium atoms interfere with themselves](https://arxiv.org/abs/2507.21211). If the noise is weak, the theory says those fringes should have been washed out. So the noise must be **strong**.

Whether both can hold depends on one question: where does a cluster's mass sit?

| Where the mass sits | Is there room left? |
| --- | --- |
| In its atomic nuclei, as the equations say | **No.** It misses by 10^17. |
| Spread evenly through the cluster | **No.** It misses by a factor of 800. |
| Spread over the cluster's quantum wave, as wide in every direction as the grating period | **Barely.** A factor of 4 to 10 is left. |

The third row is the authors' newest rule, and it's what keeps their published window open. We don't think it follows from their own equations (claim 7).

**The idea of the contradiction isn't ours.** [2603.29230](https://arxiv.org/abs/2603.29230) said this year that when interference and LIGO limits "are naively combined", the original model "is observationally excluded". What we add is the calculation for the real experiment, for each choice of where the mass sits.

**This applies to the theory with noise that is local and equally strong at every scale.** It doesn't rule out classical gravity in general. An AI referee checked the first version. **Nobody independent has checked claims 6 to 9, and no specialist has read any of it.**

![Least noise required by the sodium clusters under seven readings, against LIGO's limit. Only the two spread-cubed readings fall in the range LIGO allows.](window.png)

## The numbers

D is the noise strength in the waves, 1/alpha in [2605.05375](https://arxiv.org/abs/2605.05375). LIGO's limits come from [data to April 2025](https://arxiv.org/abs/2608.23477), for a spectrum rising as frequency cubed: D below 2.3 x 10^-67 with a uniform prior, or 7.9 x 10^-68 with a log-uniform one.

| Reading | Clusters need D above | Room left, uniform prior | Room left, log-uniform prior |
| --- | --- | --- | --- |
| Point nuclei | 3 x 10^-50 | None, short by 10^17 | None |
| Nuclei blurred by their own vibration | 4 x 10^-62 | None, short by 2 x 10^5 | None |
| Smooth ball, 8 nm across | 1.9 x 10^-64 | None, short by 820 | None, short by 2,400 |
| 2402.17844's formula: nucleus x spread x spread | 1.4 x 10^-59 | None, short by 6 x 10^7 | None |
| 2203.01982's volume: size x size x spread | 6 x 10^-66 | None, short by 27 | None, short by 77 |
| 2511.10738's formula as printed: spread cubed | 1.1 x 10^-67 | A factor of 2.1 | None, short by 1.3 |
| Same volume, with the action's own factors | 2.2 x 10^-68 | A factor of 10 | A factor of 3.6 |

The first three rows follow the action. The other four are rules the authors have published at different times, each put through the 2025 experiment.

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

**6. NUMERICAL; KNOWN in outline: with mass in nuclei, the local theory is already contradicted.** The gap is about 10^17. See the table of earlier work below.

**7. PROVED, for a slow rigid body: the wave-packet volume can't come from the action.** The proof is in the next section.

**8. NUMERICAL: smoothing the mass over the whole cluster doesn't help.** The contradiction is still a factor of 820, or 2,400 with the other prior.

**9. NUMERICAL: how much blur would save it.** Suppose gravity itself only feels mass blurred over some distance.
- The clusters need a blur above about 15 nm.
- The [XENONnT X-ray limit](https://arxiv.org/abs/2506.05507) needs more than about 1 micrometre, if the noise stays white up to X-ray frequencies.
- [Force tests](https://arxiv.org/abs/2002.11761) allow up to about 39 micrometres for one simple shape of blur.

So a window from about 1 to 39 micrometres stays open. This is no longer the local theory, and claim 4 still applies to it.

## Why

**The calculation.** In the action of 2605.05375, mass enters the decoherence as (alpha - beta) times the squared difference between the mass densities of two paths. In this interferometer the paths start together, drift 107 nm apart and meet again, over 12 ms. Adding up the squared difference along the way gives the loss of fringe contrast.

The experimenters published how much extra loss their data allow, at 95%. It's a factor of exp(-0.34). Integrating out the gravitational field only adds more loss, so we left that out.

LIGO limits alpha rather than alpha - beta. The theory needs alpha above 3 beta, which ties the two together within a factor of 1.5.

**Two methods.** We also sent simulated waves through three gratings and a random potential. The fringe falls as the formula says, for a smooth ball. The spread-cubed rule predicts almost no change there, and it's off by a wide margin.

**Proof of claim 7.** The authors describe the map as a "Schur multiplier": it multiplies each matrix element of the quantum state by a number. For a rigid body that number depends only on the separation of the two positions. It's the same for every state, wide or narrow. The wave-packet rule gives a different number for a wide packet than for a narrow one, for the same two positions. A map that does that isn't linear, so it isn't this one.

The rule comes from replacing the mass density by its average in each branch before squaring it. The average of a square isn't the square of an average, and for a small body in a wide packet the difference is huge.

**Proof of claim 5.** The energy constraint contains (16 pi G / sqrt h) times [pi_ij pi^ij - (1/2) pi^2]. Ito's lemma says white noise in the momentum pi shifts its mean by the noise covariance contracted with the same form, at each point. A covariance that's the same everywhere is a sum over wavevectors, so each wavevector adds its own share.
- Each traceless part gives +1. The trace gives 1 - 3/2 = -1/2. A positive shift means that 3 H^2 / (8 pi G) is less than the matter plus wave energy, which looks like negative dust.
- The two gravitational-wave parts are traceless and have noise 1/alpha at every frequency and wavevector. That gives 2/alpha for every wavevector.
- For uniform noise, the conserved kernel has 1/alpha in all five traceless parts and 1/(alpha - 3 beta) in the trace. So the sum is 5/alpha - 1/[2(alpha - 3 beta)], which is positive when beta is below 3 alpha/10.
- At finite wavelength the vector part is multiplied by w^2/(w^2 - k^2), which is negative for w below k. The argument stops there.

This assumes the noise strength doesn't depend on the expansion rate. The referee found the 3/10. A simulation of an unevenly expanding universe confirms both signs.

## What the authors say about the volume

We've tried to be fair here. The authors have been open that this step is uncertain.

- **[2203.01982](https://arxiv.org/abs/2203.01982) (2022)** takes size x size x spread, because "we could imagine measuring the y,z directions without effecting the coherence". It also says of the dependence on the packet: "one imagines that using a filter to create narrower wave-packets in an interference experiment is unlikely to change the decoherence rate." We agree with both.
- **[2402.17844](https://arxiv.org/abs/2402.17844) (2024)** defines the volume as "the probability density over which the mass of the particle is distributed", and uses the size of a nucleus in one direction.
- **[2511.10738](https://arxiv.org/abs/2511.10738) (2025)** moves to spread cubed. It calls the earlier choice an "unrealistic assumption", because longitudinal localisation would affect the pattern.

On that last point, the 2025 experiment gives a longitudinal coherence length of 160 to 350 femtometres. That is far shorter than the cluster, and the fringes were there. So the earlier choice looks realistic for this experiment.

The authors' [status update of 1 October 2026](https://superposer.substack.com/p/postquantum-gravity-a-status-update) says about five orders of magnitude remain open. That uses the 2011 molecules and spread cubed.

## What would keep the theory alive

1. **The noise is stronger at short distances.** LIGO tests hundreds of kilometres and more, and the clusters test nanometres. 2402.17844 suggests that the diffusion may grow at short distances. If it runs at the one-loop size known from [quadratic gravity](https://arxiv.org/abs/1403.4226), D changes by about one part in 10^66 between the two, which is nothing. It would need some stronger effect. **This is the weakest point of our argument.**
2. **Gravity blurs mass over 1 to 39 micrometres.** See claim 9.
3. **Noise in waves isn't tied to noise in Newton's potential.** It is in the theory's two-constant family. Outside it, the comparison fails.
4. **The noise hasn't been on for the whole history of the universe.** LIGO's limit weakens in proportion.
5. **The linear theory doesn't hold.** 2605.05375 calls its own bounds "preliminary" for this reason.

## What would close the last window?

This matters only for the weakest reading, spread cubed.

- **LIGO.** The limit at 25 Hz has to fall from 7.5 x 10^-10 to about 7 x 10^-11. Merging black holes and neutron stars are predicted to make 6 x 10^-10 there, so they'd have to be separated out by their different spectrum. The next run alone looks unlikely to do it.
- **Heavier clusters.** 2507.21211 says that slowing clusters to about 25 m/s would let its machine test masses above a million atomic units. Fringes from such a run, with the same relative loss, would need D above 5 x 10^-66. That is 20 times above LIGO's limit, and it would close every reading in the table. This is the better bet.

## Known already, and what we add

| Paper opened | What it has | What we add |
| --- | --- | --- |
| [2603.29230v2](https://arxiv.org/abs/2603.29230), "Experimental constraints" | The model is "observationally excluded" if the two limits are "naively combined". It uses the 2024 molecule limit and LIGO's instantaneous sensitivity. | The 2025 clusters, LIGO's background search, and what each volume gives. |
| [2203.01982](https://arxiv.org/abs/2203.01982) and [2307.02557](https://arxiv.org/abs/2307.02557) | The ultra-local, non-relativistic version is "already ruled out", from table-top noise and interference. | The relativistic family, where 2605.05375 finds the theory "viable given current observational bounds". |
| [2511.10738v1](https://arxiv.org/abs/2511.10738) | Penington's argument: LIGO against a limit inferred from the LHC "leaves little apparent room". Expects heating to give the strongest bound in time. | A closed window without the LHC. |
| [2611.38148v1](https://arxiv.org/abs/2611.38148) | Blur limited from both sides, for a related model. Leaves the sodium experiment out because it "lies outside our two-branch approximation". | That calculation. |
| [2603.26075](https://arxiv.org/abs/2603.26075) | Treats the masses' positions as operators, as we do. Limits from LISA Pathfinder. | LIGO and interference. |
| [2605.05375v2](https://arxiv.org/abs/2605.05375), "Waves in FLRW" | The wave spectrum, LIGO's limit, and a cut-off above 100 m without cosmic expansion. | The expanding background and a data fit. |
| [2407.13820v2](https://arxiv.org/abs/2407.13820) | Positive phantom dust from scale noise. | The opposite sign for shape noise. |

**We found no earlier example** of claims 7 and 8, of the sodium experiment applied to this theory, or of the sign in claim 5. We searched arXiv, the web and the papers citing the closest ones on 26 December 2026. The terms are in [LOG.md](LOG.md). A miss is quite possible.

## Limits

- The cluster's size, speed and mass are the paper's mean values. We didn't average over the spread in mass (143 to 197 kDa) or speed.
- The allowed loss, 0.34, was published for a slightly different kind of decoherence. The change in shape is small for a ball this size.
- The spread of vibrating nuclei assumes a Debye temperature of 150 K, which we didn't check. Only the second row of the table uses it.
- Real clusters are made of nuclei. The smooth ball is a stand-in for a blur of a few angstroms.
- The X-ray limit in claim 9 was derived for a collapse model with the same kind of decoherence. 2402.17844 says the full theory "does not reduce to a Lindblad equation", so that step is less safe.
- The expansion fit in claim 3 uses distances only.

## Check it

```bash
python scripts/verify.py
```

It takes about a minute and needs NumPy, SciPy and SymPy.

- `scripts/interference.py`, `window.csv`: the sodium clusters, the wave simulation and the figure (needs Matplotlib).
- `scripts/kill_test.py`, `scripts/modes.py`, `kill_test.csv`: energy at each epoch, three ways.
- `scripts/fit.py`, `fit.csv`: the fit to today's expansion.
- `scripts/cutoffs.py`, `region.csv`, [`region.png`](region.png): the cut-off tests, in the weakest reading.
- `scripts/phantom.py`: the sign of the phantom dust.
- `REFEREE.md`, `scripts/referee_*.py`: the referee's report on the first version, and its code.

**What would change our mind.** A derivation of the wave-packet volume from the action, a reason why the couplings grow sharply at short distances, or an error in how the action's mass term applies to a cluster.
