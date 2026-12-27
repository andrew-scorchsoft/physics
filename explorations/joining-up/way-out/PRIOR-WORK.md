# Has anyone already done this?

*27 December 2026. AI work, by the same agent that did the working. A separate search is still needed before anyone writes this up.*

**Verdict.** Delays in the pull with a preferred frame, the drag they cause, and pulsar limits on it are **KNOWN** (Yang and others). So are two things this page first claimed for us. Caponi's note ([Zenodo 25095781](https://zenodo.org/records/25095781), v7.9, section 2) already says that a record that sources gravity needs a zero average delay, because otherwise a moving body brakes against the double pulsar. It also shows that every causal filter of frequency with zero average delay must amplify some frequency, by an identity like ours, and that the amplification can be arbitrarily small. **What we add** is a least delay in seconds from the sky, for filters that never amplify, and filters that depend on wavelength.

We found no earlier example of the sound-cone filter as a way to darken the vacuum, the theorem that passive drag driven by the stress itself can't quiet the vacuum, or the shower argument. The delay bound has since become the referee's stronger version, and **nobody has searched for that wording**: a causal filter that's never above 1 must lag by a least amount if it cuts off high frequencies.

## The closest work

| Work | What it has | What it lacks |
| --- | --- | --- |
| **Caponi**, "Vacuum energy creation in local objective-collapse models and its cosmological bill", [Zenodo 25095781](https://zenodo.org/records/25095781), v7.9, 11 December 2026, not peer reviewed. **The closest on the vacuum** | A vacuum glow made finite by smearing in space and time in a preferred frame, with a bound from ionising light. The memory must have zero average delay, or a body brakes itself "against the double-pulsar data" (from v6.6). "Every causal kernel with zero mean delay amplifies some frequency", and "the gain can be arbitrarily small, but not zero" (from v7.1, 18 November 2026). An explicit filter with zero average delay and zero third moment. The longest memory the double pulsar allows | A least delay in seconds for filters that never amplify. Filters that depend on wavelength, or a speed of sound |
| **Yang, Price, Smith, Adhikari, Miao and Chen**, "Towards the Laboratory Search for Space-Time Dissipation", [1504.02545](https://arxiv.org/abs/1504.02545). **The closest on the drag** | A causal, delayed Einstein equation with "a preferred frame" (section II). A moving sphere brakes by its own past field, a = -(GM/R³) v ∫ t K dt (eq 3.1). Limits from binary pulsars, the Earth's orbit and the lab (table I). They tie it to Diósi-Penrose decoherence | The vacuum, and so a least delay. We use our own pulsar estimate, which is weaker than their table I |
| **Diósi**, "Note on Possible Emergence Time of Newtonian Gravity", [1209.2110](https://arxiv.org/abs/1209.2110); "Equation and test of possible delay time of Newton force", [1406.1338](https://arxiv.org/abs/1406.1338) | The exponential delay kernel, with a time near 1 ms suggested by collapse models. They see that it "depends on the choice of the inertial frame", and use the source's own frame instead. "Perhaps no Galilean invariant many-body model is able to capture a finite emergence time" | The vacuum. Section 5 here is about the version they turned down |
| **Oppenheim and Sajjad**, [2605.05375](https://arxiv.org/abs/2605.05375), Appendix C | Noise with a preferred frame for classical gravity. "Preferred frame effects could therefore theoretically provide another handle on this theory", though they expect lab and sky signals to be very small | A frame in the average |
| **Pearle**, "Quasirelativistic quasilocal finite wave-function collapse model", [quant-ph/0502069](https://arxiv.org/abs/quant-ph/0502069) (abstract only: the PDF wouldn't download) | **A preferred frame as a way out of vacuum heating, for collapse.** Its time order picks a frame, the breach shrinks over a Compton wavelength, and "it has no (infinite) energy production from the vacuum state" | From the abstract: no pull, no link between response and noise |
| **Cline, Jeon and Moore**, [hep-ph/0311312](https://arxiv.org/abs/hep-ph/0311312) (as opened for [glow](../glow/PRIOR-WORK.md)) | The gamma-ray sky limits a frame-dependent cut-off for ghosts, to about 3 MeV | Classical gravity, delay, drag |
| **Liberati and Maccione**, [1309.7296](https://arxiv.org/abs/1309.7296) | Lorentz-violating *dissipation* and limits on a "spacetime viscosity" from high-energy particles. They stress that causality ties dispersion to dissipation | Gravity's pull, noise, the vacuum |
| **Gavassino**, [2111.05254](https://arxiv.org/abs/2111.05254) | A causal theory that's stable in one frame is stable in all | We use it as a cross-check |
| **Carlip**, [gr-qc/9909087](https://arxiv.org/abs/gr-qc/9909087) (abstract and introduction read) | Why Einstein's gravity shows almost no aberration although it travels at light speed: velocity-dependent terms cancel it | A delay on top of that, which nothing cancels |
| **Collins and others**, [gr-qc/0403053](https://arxiv.org/abs/gr-qc/0403053) | Loops turn high-energy Lorentz violation into large low-energy effects unless tuned | Gravity that switches off early |
| **Miki and others**, [2611.17642](https://arxiv.org/abs/2611.17642) | Feedback models with a retarded response, and a remark that they can cover "gravitational dissipation arising from different physical mechanisms", citing Yang and others | The vacuum, a rest frame |

## What was searched

All on 27 December 2026.

- **INSPIRE:** 20 full-text queries. They paired classical-quantum, postquantum, collapse, stochastic gravity, feedback, Hořava, khronon and aether with preferred frame, Lorentz violation, friction, drag, delay, vacuum heating and dissipation. One failed. We read the newest eight titles of each. Also everything that cites Diósi's note (7) and Yang and others (3), by title.
- **arXiv:** eight abstract searches. The only hit on collapse with a preferred frame was Pearle's, above.
- **Zenodo:** six searches, newest first. They match loosely. Nothing relevant by title.
- **GitHub:** five repository searches. Nothing relevant.
- **Web:** six searches, four of them deeper.

**Gaps.** We didn't search for the shower argument under its likely names (missing energy into hidden sectors, unparticles, extra dimensions), where a similar trade-off may exist. We didn't open Vladimirov on passive systems, whose theory of the light cone contains steps 1 and 2 of Theorem 4, or Weinberg's soft-graviton paper. INSPIRE's full-text search misses papers.

**The sound-cone law and Proposition 4.** The second referee searched arXiv, INSPIRE, Zenodo and the web, and lists what they opened in [section 7 of their report](REFEREE-SOUND.md#7-who-has-what). They found no earlier example of the filter. GitHub wasn't searched. Friction that vanishes below the speed of sound is KNOWN (Landau). Berezhiani, Elder and Khoury ([1905.09297](https://arxiv.org/abs/1905.09297)) find that gravity can weaken that rule. Slow modes that drain fast stars are KNOWN in MOND models (Mistele, [2103.16954](https://arxiv.org/abs/2103.16954)). The author opened only Caponi's note and Vijaykumar and others ([2302.09651](https://arxiv.org/abs/2302.09651)) from that list.
