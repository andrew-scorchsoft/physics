# Referee report on T05-16

26 December 2026. AI referee, not the author. No specialist has read either document.

I worked out my own answers from the source papers before opening the authors' files. My code is `scripts/referee_check.py` (energy, LIGO, molecule floor) and `scripts/referee_fit.py` (my own expansion fit). Neither imports the authors' code. I also ran `verify.py`: every line passes.

## Verdict

| Claim | Verdict |
| --- | --- |
| 1. Energy at each epoch | **Holds.** I get 1.2 x 10^-31, 64 and 3.0 x 10^13. |
| 2. The energy law | **Holds.** Same factor of 48 pi^3 from the kernel in 2605.05375. |
| 3. 30 to 42 m | **Fails as worded.** The sums are right for the experiment used, but that experiment is from 2011. A 2025 one, put through the same formula, gives about 300 to 750 m. |
| 4a. Function of p^2 | **Holds, but KNOWN.** Pearle published the argument in 1999. |
| 4b, 4c. Wavelength, frequency | **Hold, with fixes.** Both get stronger with the 2025 data. |
| 5. Negative phantom dust | **Holds, with fixes.** The sign is right. The 3/13 depends on a noise rule that breaks the Bianchi identity. |

## The three problems that matter

### 1. The molecule limit is out of date, and its 0.1 seconds looks wrong

The floor comes from a footnote in 2511.10738, for the 2011 experiment of Gerlich and others.

- **The mass.** The authors are right that the footnote has a slip. The paper gives 6,910 atomic mass units, which is 1.15 x 10^-23 kg.
- **The time.** The footnote uses 0.1 s. The paper gives a wavelength near 1 pm, which at that mass means 58 m/s. It puts the pattern 105 mm behind the second grating. If the first two gratings are the same distance apart, the flight takes about 3.6 ms. That lowers the floor by a factor of 27, and the cut-off to about 11 m.
- **A better experiment exists.** [2507.21211](https://arxiv.org/abs/2507.21211) saw fringes for sodium clusters of 172 kDa, with a grating period of 133 nm, gratings 0.983 m apart and a speed of 160 m/s.

| Input, always with volume = spread cubed | Floor on D in the waves | Cut-off, pressure-only case |
| --- | --- | --- |
| Gerlich, 0.1 s as quoted | 0.8 to 1.2 x 10^-71 | 32 to 36 m |
| Gerlich, 3.6 ms flight | 3 to 4 x 10^-73 | 11 to 12 m |
| Sodium clusters, 2025 | 0.7 to 3.6 x 10^-68 | 310 to 530 m |

The two numbers in each row are the action in 2605.05375 and the footnote's formula. They differ because the footnote has a factor N^(2/3) that I can't get from the action. The case where waves add to the energy gives cut-offs 1.4 times longer (440 to 740 m for sodium).

**This changes the LIGO section too.** At the sodium floor the spectrum is 2 x 10^-11 to 1.2 x 10^-10 at 25 Hz. LIGO's limits are 7.5 x 10^-10 and 2.6 x 10^-10. The window is a factor of 2 to 30 wide, not 10,000. "Not one worth running now" no longer follows.

**The volume rule decides everything.** Reading 2605.05375's action with the mass inside nuclei of 10^-15 m, instead of spread over the wave packet, gives a floor near 10^-49. That is far above LIGO's limit, so the local theory would already be dead. The README mentions this in one line. It needs to be next to the headline.

### 2. Claims 3 and 5 don't use the same accounting

The pressure-only case includes the negative dust left by the two tensor parts. I checked that this is exactly one unit of Q, lost as dust for each unit of Q gained as waves. But claim 5 counts all five shape parts and the trace. At beta = 0 that is 2.25 units.

With 2.25 units my fit gives a cut-off near 62 m, not 30 m, for the authors' own floor. That number leaves out the scalar mode's own waves, so it's a guide only. The direction is what matters: claim 5's rule tightens claim 3.

It also means that if claim 5's rule is right, the noise's total effect today is **negative** energy. "3 x 10^13 times the critical density" is the energy in the waves, not the net effect on expansion.

### 3. The 3/13 belongs to a noise rule that isn't conserved

The authors take the local kernel and invert it. The appendix of 2605.05375 says that this diffusion matrix violates the Bianchi identity, and replaces it with a conserved one that gives the same action. So does [2603.29230](https://arxiv.org/abs/2603.29230).

For uniform noise the conserved kernel has size 1/alpha in each shape part and 1/(alpha - 3 beta) in the trace. The sum then changes sign at **beta = 3 alpha/10**, not 3 alpha/13. The paper's full positivity needs beta at or below alpha/4, so with the conserved kernel the average is negative for **every** fully positive coupling. This is a cleaner result than the one claimed.

With the local kernel, the positive window is only 3/13 to 1/4 of alpha. Above 1/4 the trace noise has a negative variance, so "unless beta > 3 alpha/13" is wrong there.

## Attacks that failed

| Attack | Result |
| --- | --- |
| Factors in Q | None wrong. My route: the action gives 4D for each wave mode, two polarisations, and the standard wave energy. It also returns the spectrum in 2605.05375 in the constant-friction limit. |
| LIGO's limit | 3.1 x 10^-67 for a spectrum limit of 10^-9. The authors use 7.5 x 10^-10 from Table IV of 2608.23477, which I checked, so 2.3 x 10^-67 is right. |
| The expansion fit | My fit gives 42 m and 31 m, against 42 m and 30 m. The DESI and prior numbers match the paper. |
| Does a limit on mass noise bound wave noise? | Yes, inside the two-constant family. The primary decoherence rate goes as alpha - beta, integrating out the potentials only adds to it, and alpha > 3 beta gives the factor 2/3. Outside the family there's no useful bound: a slow molecule's tensor stress is about 10^-13 of its mass. 2605.05375 says the same: the tensor channel "has at present only an upper bound". |
| The trade-off mode by mode | Fine for steady Gaussian noise with an unchanged response to matter: the condition holds separately at each frequency and wavenumber. It needs that last assumption. If the response falls too, that's smearing, and force tests limit it. |
| The Doppler argument | Sound. A static pattern gets frequency v.k in the cosmic frame. Decoherence blows up in any direction where the noise is missing, so all directions count and the excess is about 10^15. The authors drop 10% of directions and quote 10^12, which is on the safe side. |
| Ito against Stratonovich | No difference if the noise strength depends only on the metric. It does matter if the strength depends on the expansion rate, as in the Hubble-volume averaging of 2407.13820. The shape part keeps its sign there. The trace part gets bigger, so the threshold moves. |
| Choice of lapse | The sign is the same for any lapse fixed in advance. Which noise counts as "momentum" noise depends on the slicing. |
| Short distances | The drift is infinite without a cut-off. The sign needs the same cut-off for all six parts. |
| Noise in the constraints | Not covered, as the README says. If all ten equations have zero-mean noise, the average constraint shift is zero by definition, so claim 5 needs its assumption. |

One addition to 4a. "Zero" is not a failure in itself: noise that vanishes on the light cone and is present in slow fields makes no steady wave energy. The authors rule it out through infinite decoherence, and I agree. Near the cone, if the noise falls as |p^2|^s with s below 1, the energy is still infinite. With s of 1 or more, the decoherence integral diverges for anything that emits waves. That covers power laws. The step needs matter to emit waves as in general relativity, and it isn't part of what is marked PROVED.

## Earlier work

- **[Pearle, quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046) (1999) has 4a.** It treats a relativistic collapse model with noise of any spectrum G(k^2). Section IV: the energy made is "proportional to G(mu^2) (and infinite, because it is also proportional to" the integral over all k). If G vanishes there, "there is no phi-particle production out of the vacuum" at that order. Section I: "if any momentum mode of the vacuum is excited, then all must be excited." It then chooses noise with only spacelike momentum, which is the zero branch. [Pearle 1412.6723](https://arxiv.org/abs/1412.6723) repeats the argument. The gravity version, with the decoherence step, is what's left to claim.
- **4c, the idea.** Collapse-model papers already treat coloured noise as having a rest frame, probably the cosmic one, and discuss boosting it to the lab: [1807.11450](https://arxiv.org/abs/1807.11450) and [1605.01891](https://arxiv.org/abs/1605.01891). I read search extracts of these two, not the papers. I found no use of it with wave energy.
- **4b.** Smearing with force tests is in 2611.38148, as the README says.
- **5.** I found no earlier example of the opposite sign. [2502.05829](https://arxiv.org/abs/2502.05829) has tensor modes making noise in the constraint, but I saw no mean shift or sign in a keyword search of its text. 2510.20207 has a scalar mode of negative energy, which is a different effect.

Searched on 26 December 2026: arXiv (collapse models, Lindblad equations, causal-set diffusion, unimodular diffusion, constraint violation, phantom dark matter), the web, and papers citing 2407.13820 and quant-ph/9902046. The citation list for 2605.05375 was refused by the server, so I didn't check it.

## Required fixes, with wording

1. **Claim 3.** "If the waves gravitate, the cut-off must be longer than about 300 to 750 m at the weakest coupling allowed by 2025 cluster interference (2507.21211), and about 1 to 1.4 km at LIGO's limit. This assumes the mass is spread over the wave packet, taken as the spread cubed. The 2011 molecule data alone give 30 to 42 m with the published coherence time of 0.1 s, or about 11 to 17 m with the flight time."
2. **Next to the headline.** "If the mass is taken to sit in nuclei instead, interference and LIGO already contradict each other and no local version survives."
3. **Claim 1.** After "critical density": "This is the energy in the waves. Under the rule in claim 5 the noise also leaves negative dust, and the net effect on expansion is negative."
4. **Claim 4a.** "KNOWN: Pearle (1999) for collapse models. Applied here to gravitational waves." Drop "This is the part we didn't find elsewhere" for this part.
5. **Claim 4, opening.** "Take the theory's local noise, multiply all of it by the same falling function of one variable, and leave the response to matter unchanged."
6. **Claim 5.** "For uniform noise added to the momentum equation, each traceless part shifts the average constraint by -2 times a trace part of the same size. With the conserved kernel of 2605.05375 the sum is negative for every coupling with beta at or below alpha/4. With the unconserved local kernel it's positive only for 3/13 < beta/alpha < 1/4."
7. **LIGO section.** Redo it with the 2025 floor.

## Is it worth a paper?

**Not as it stands, but a short one is within reach.** Claims 1 and 2 are a textbook sum that closes a gap 2605.05375 names. Claim 4a is known. Two results could carry a note:

- **The window is nearly closed.** The 2025 clusters and LIGO, in the authors' own convention, leave a factor of about 2 to 30. This needs a proper decoherence calculation for that experiment in place of the "spread cubed" rule.
- **Shape noise makes negative dust.** This bears directly on the phantom dark matter claim. It needs the conserved kernel treated at every wavelength, not only for uniform noise.

**What would change my mind.** On claim 3: a reason the cluster data don't apply, or a derivation of the 0.1 s. On claim 5: a calculation with the full conserved kernel that gives a positive average.
