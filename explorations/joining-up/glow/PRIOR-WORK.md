# Has anyone already done this?

*27 December 2026, AI work. This joins three searches: two by the authors of the merged proofs, and a [full one](../SEARCH.md) by a separate agent (claim 2 there lists what was searched). The papers below were opened again for this page unless it says otherwise.*

**Verdict.** The ingredients are published: the average pull sets a least noise, noise at timelike momentum makes light, and a relativistic rate summed over boosts is infinite. **We found no earlier example** of joining them to say that the rest frame must sit in the average pull and not just in the noise. It's a short step, and several of these authors could have written it.

**Not searched:** the order G² result for mixed spins (section 5 of the [proof](PROOF.md)). It needs its own search before anyone calls it ours.

## What we build on

| Work | What it has | What it lacks |
| --- | --- | --- |
| **Caponi**, [Zenodo 25095780](https://zenodo.org/records/25095780), v7.9, 11 December 2026, not peer reviewed. **The closest.** We checked that this is still the latest version | Open question 4, quoted below. The glow for one smeared noise with a rest frame | A size for the least glow from Einstein's response alone. What happens when the average is relativistic but the noise isn't. Order G² |
| **Fabiano, Fujita, Matsumura and Carney**, "Minimal noise in non-quantized gravity", [2603.26075](https://arxiv.org/abs/2603.26075) | A least noise fixed by the average pull alone, for any model that can't entangle masses | It's for slow masses (Galilean symmetry). No light, no vacuum |
| **Pearle**, [quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046) | Noise G̃ at timelike momentum makes pairs at first order. Coupling to light means "we must have G̃(k²) ≡ 0 for k² ≥ 0 to prevent photon production". Spacelike noise still makes pairs, "in higher orders than the first". Dropping time-ordering stops it, and the price is spread outside the light cone | Gravity, a pull, and noise with its own frame |
| **Cline, Jeon and Moore**, [hep-ph/0311312](https://arxiv.org/abs/hep-ph/0311312) | Our method, for ghost fields. The gamma-ray sky limits a frame-dependent cut-off to about 3 MeV. A relativistic cut-off "on the virtuality" still leaves "a divergent integral over the boost". Not counting pairs that take longer than the age of the universe to form | Classical gravity and noise |
| **Garriga and Vilenkin**, [1202.1239](https://arxiv.org/abs/1202.1239) | Call the infinite boost sum "the following standard argument". **Also a way out:** if the vacuum starts on some surface, the sum is finite when the force is smeared over a time and length | Classical gravity |
| **Bednorz and Belzig**, [2203.13187](https://arxiv.org/abs/2203.13187) | "Relativistic invariance implies the disappearance of fluctuations for the space-like spectrum" at zero temperature. For a conserved tensor only the trace part can survive (their eq 8, as opened for [wave 1](../../wave-1/t05-34/PROOF.md)) | Decoherence, response, a rest frame in the noise |
| **Oppenheim and Panella**, [2511.10738](https://arxiv.org/abs/2511.10738) | Memoryless classical waves gain energy at a rate that grows as the cube of the cut-off. If that energy gravitates, "the cutoff needs to be l > 10² m". They stress that this "relies heavily on simplistic assumptions" | It's the energy of the classical field itself, not light made from the vacuum |
| **Miki and others**, [2611.17642](https://arxiv.org/abs/2611.17642) | A record-and-feedback model of linearised gravity. If the hidden noise sources share quantum links, "the monitoring-feedback system can reproduce the noise and commutators of linearized quantum gravity" | The vacuum. It shows which of our assumptions carries the weight: the record must be truly classical |

**Caponi's open question 4, in full:**

> Our argument that the tachyonic road is closed when the record sources gravity. For a linear Gaussian measurement with linear feedback, the decoherence splits into back-action and feedback noise, and positivity gives ker D ⊆ ker V† (what is not decohered cannot be seen by gravity). For general Markovian classical–quantum dynamics the same condition appears in Layton et al. as (I − D₀D₀⁻¹)D₁ = 0; we use it with memory, where it follows from the decomposition. A dark vacuum then needs a gravitational response that vanishes at all timelike four-momenta. No response with one-sided time support (retarded, or instantaneous on the preferred slices) can do this, by analyticity and uniqueness (Titchmarsh, Paley–Wiener). If this is right, the glow is forced in record-sourced models, and the tachyonic road stays open only for pure collapse models.

Our Theorem 1 supports that argument and puts a size on the glow. It adds one repair, since friction can hide the glow at first order (Corollary 1). He also says "the preferred frame alone is not the cure", about his own smeared noise.

## Which published models does it touch?

| Model | Does it apply? | Why |
| --- | --- | --- |
| **Oppenheim and Sajjad**, [2605.05375v2](https://arxiv.org/abs/2605.05375), Appendix C, repair (a): noise with a preferred frame | **Yes, if the average equations stay Einstein's at every boost.** Our reading is that they do, since only the noise matrix is changed | Theorem 1 |
| The same, repair (b): "restrict the kernel to time-like p" | **Yes, directly, on the same condition** | Timelike noise is what makes light at first order |
| **Oppenheim, Russo and Weller-Davies**, [2401.05514](https://arxiv.org/abs/2401.05514), Nordström gravity (trace only) | **Yes for its weak-field version on flat space, if the matter has a massive scalar** (Theorem 2). Light isn't touched, because it has no trace | Its average equation is relativistic. Its memoryless decoherence already heats the vacuum at first order. What we add is that no other choice of noise repairs it |
| Our own [wave 2](../../wave-2/break-t05-34/), Proposition 5: Einstein's average, with noise in the frame of all matter | **Yes**, once light is a quantum field | Theorem 1 |
| Tilloy and Diósi's Newtonian model, and other slow-mass models | **No** | The average pull isn't relativistic |
| Gravity that follows an average of the quantum state | **No** | Not linear in the quantum state |
| Collapse models with no pull | **No** | F = 0, so there's no floor |
| Models that subtract the vacuum's glow ([Piccione 2610.10980](https://arxiv.org/abs/2610.10980), [Gundhi, Diósi and Carlesso 2507.06954](https://arxiv.org/abs/2507.06954); opened earlier, not again) | **No** | They give up positivity on ordinary states, or drop the term |
| Pearle's model without time-ordering | **No** | It isn't causal in our sense |

## In fairness to the authors we discuss

**Oppenheim and Sajjad** don't claim a finished theory.

- They "do not speculate about the origins of either and suspend a detailed investigation to future work".
- Their framed noise "reproduces Einstein gravity in the quasi-static limit". They don't promise more than that.
- They call their experimental results "preliminary", because they use the linearised action and "we do not know at what scale perturbation theory breaks down".
- They already give a cut-off. If the noise in gravitational waves keeps its spectrum throughout, the bound "requires the UV cutoff to satisfy l ≳ 10² m, which is far above the millimeter scale to which gravity has been probed. With scale-independent couplings, this would rule out the theory." They expect the coupling to change with scale, and say that a definite answer "requires a full treatment on an expanding background".
- They say that searches for broken Lorentz symmetry "are insensitive" to the framed noise. We have nothing against that. Our point is about light made from the vacuum, and we found no mention of that in the paper.

So our result narrows two sketches. It doesn't rule out their theory. If the average response itself stops being Einstein's at high boost, or the theory is only meant below about 0.7 MeV and above about 50 micrometres, nothing here hurts it.

**Oppenheim, Russo and Weller-Davies** offer the Nordström model as "an interesting toy model" and a proof of principle. They say that it "does not predict the bending of light", in "direct contrast" with observations. They also say the need for higher-derivative terms "is suggestive that Equation (25) describes an effective theory". For Einstein's equations they report that a positive noise matrix that captures "the transverse part of the Einstein equations is not possible in Lorentzian signature".

## Also used

[Dobrynina, Kartavtsev and Raffelt, 1412.4777](https://arxiv.org/abs/1412.4777) for light's refraction in the microwave background (0.511 x 10^-42). The sky data are cited in section 7 of the proof. For those we relied on the first authors' and the referee's reading.
