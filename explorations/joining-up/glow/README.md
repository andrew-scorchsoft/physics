# Classical gravity: the hidden rest frame has to sit in the average pull

> **Changes are on the way.** A [final referee](REFEREE-FINAL.md) found the main proofs sound but four things wrong here. The setting must say that any other noise is independent of the record, or there's a counterexample. Equation (3) is wrong for noise from decoherence, though the theorem can be repaired. The tests at 52 micrometres are of the pull between masses, not on light. And "at least 25 powers of ten" is the figure for any mix, not for the trace-only pull.

**27 December 2026. AI work, checked by other AI agents. No specialist has checked it. It doesn't meet the project's bar.** It answers part of a question that Mario Caponi left open on 11 December 2026: open question 4 of [Zenodo 25095780](https://zenodo.org/records/25095780). He argues, tentatively, that if gravity comes from a classical record, then causality forces empty space to glow. We support that, work out the least glow, and ask who has to break relativity to keep it finite.

## The short answer

Suppose gravity is a classical, noisy field. Its pull on matter then needs a least amount of noise. If that noise looks the same to every observer, things go wrong, so some authors suggest noise with its own rest frame.

**That isn't enough.** The *average pull* sets the least noise. If the average is relativistic, the least noise is too, whatever frame the actual noise has. That noise makes pairs of photons out of empty space, equally at every speed. There's no top speed, so the total is infinite. Louder noise only makes more.

So the rest frame has to show up in the average pull. For Einstein's pull on light, a glow this bright would be seen unless the average changes by a pair energy of about **0.7 MeV**. That assumes Einstein's law, tested for static fields down to 52 micrometres, also holds there for changing ones.

## What we claim

**Setting.** Flat space. Evolution linear in the quantum state, with positive probabilities, unchanged on average by shifts in space and time. The part of the pull we discuss is carried by a classical record that matter feels directly, noise included. The record's average response F is linear for weak sources. Noise, memory and decoherence are otherwise free, may have a rest frame, and may come with extra friction.

| | Claim | Status |
| --- | --- | --- |
| **(a)** | **Order G, any noise with finite second moments.** At timelike P the vacuum makes light at a rate of at least (\|F2\| - \|Im F2\|) s²/(8 pi) per d⁴P/(2 pi)⁴. That's G s for Einstein's response. If F2 is also causal and relativistic, the total is infinite, unless F2 is pure friction at every s > 0. In that case it has no exact 1/Q² part | **PROVED** at lowest order. Refereed before the merge |
| **(b1)** | **Order G², uniform Gaussian noise, a trace-only pull, and a massive scalar that feels the trace.** If F is causal, relativistic and not zero, the rate is infinite | **PROVED** at lowest order. Refereed before the merge |
| **(b2)** | **The same for any mix of spin 2 and spin 0,** for an elementary massive scalar with any curvature coupling. No static pull is needed | **PROVED as written, at lowest order. NOT YET REFEREED** |
| **(c)** | If F2 is Einstein's for all timelike p² down to -1/(52 micrometres)², up to a total pair energy E in the cosmic frame, then E can't exceed about **0.7 MeV** | **NUMERICAL.** Three codes agree |
| **(d)** | If a trace-only Newton pull is exactly relativistic between 52 micrometres and 1 metre, space fills with pions. To avoid it, the pull must stop being relativistic by a boost of about **4 x 10¹⁰** | **NUMERICAL, order of magnitude. NOT YET REFEREED** as merged. Two codes agree |

F2 is the spin-2 part, s is the pair's invariant mass squared, and hbar = c = 1. "Infinite" means that the lowest order has no finite rate in unlimited time.

## Which theories does it touch?

- **Yes:** both repairs sketched by Oppenheim and Sajjad ([2605.05375](https://arxiv.org/abs/2605.05375), Appendix C), if the average stays Einstein's at every boost. Also the weak-field version of the trace-only theory in [2401.05514](https://arxiv.org/abs/2401.05514), if its matter has a massive scalar.
- **No:** Newtonian models such as Tilloy and Diósi's, gravity that follows an average of the quantum state, collapse models with no pull, and models that subtract the vacuum by hand.

Oppenheim and Sajjad present their repairs as sketches for future work. They already say that their linear theory may need a cut-off above 100 metres, unless the couplings change with scale, as they expect. **We narrow their options. We don't rule out their theory.** [The full table and quotes](PRIOR-WORK.md#which-published-models-does-it-touch)

## The numbers, with their assumptions

- **0.7 MeV** (a boost of 2 x 10⁸) goes with metric disturbances at 52 micrometres, as c divided by frequency. Each photon's own wavelength over 2 pi is twice that. A sky ten times brighter would give 1.4 MeV. [Other lengths](PROOF.md#7-numbers-from-light-at-order-g)
- **If the average is exactly relativistic,** only the time a pair needs to form limits light at order G. Then light must stop feeling Einstein's pull below **tens of metres, roughly 20 to 150**. It depends on how you treat the microwave background: 20 is cautious, 43 ignores its refraction and 150 includes it.
- **At order G² that way out closes** for the trace-only pull in (d). The glow is too bright by at least 25 powers of ten.

No experiment has tested the average pull at these boosts, so nothing here clashes with data.

## What isn't ours

The least noise set by the average pull is in [2603.26075](https://arxiv.org/abs/2603.26075) for slow masses. The boost sum is called "standard" in [1202.1239](https://arxiv.org/abs/1202.1239). The gamma-ray method, with the same cuts, is Cline, Jeon and Moore's ([hep-ph/0311312](https://arxiv.org/abs/hep-ph/0311312)). Two kicks making pairs is Pearle's ([quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046)). The rule for noise that treats all observers alike is Bednorz and Belzig's ([2203.13187](https://arxiv.org/abs/2203.13187)). [2511.10738](https://arxiv.org/abs/2511.10738) has the energy that builds up in the classical waves themselves. [2611.17642](https://arxiv.org/abs/2611.17642) shows why the record must be truly classical: with quantum links in the noise, the same set-up copies quantum gravity.

We found no earlier example of the joined statement. We haven't searched for (b2) on its own.

## Who would do something differently

People completing a relativistic classical gravity. They'd have to choose where the *average* law breaks relativity, instead of changing only the noise. That's perhaps ten groups.

## What it leaves open

- **What average law works?** Can someone write one with a rest frame that gives Newton's force and light bending, passes the pulsar tests, and stays dark enough?
- **Does (b2) hold for real matter?** It's shown for an elementary scalar. Electrons need a sum over spins, and pions are only partly covered.
- **Can strongly non-Gaussian noise keep order G² dark?** Our matrix inequality says nothing about it.
- **Does a beginning help?** Garriga and Vilenkin tame the boost sum with a starting surface and a smeared force. Nobody has tried it here.
- **Can part of the pull bypass the record** without making gravity quantum? The floor covers only the part that the record carries.

## What would change our mind

- A linear theory with a classical record, positive probabilities and a causal, relativistic average that keeps the vacuum dark, or finitely bright, at order G.
- A mistake in step 1 or step 5 of [section 5](PROOF.md#5-any-mix-of-spin-2-and-spin-0-at-second-order-not-yet-refereed). Those are the newest parts.
- Evidence that Einstein's average response on light already fails at 52 micrometres for changing fields. Then (c) wouldn't apply.

## Files

[Proof](PROOF.md) · [Earlier work](PRIOR-WORK.md) · [Dead ends](DEAD-ENDS.md) · [Second referee's report](REFEREE-GAP.md)

| Script in `scripts/` | What it does | Time |
| --- | --- | --- |
| `rate.py` | The glow at order G, two ways | 10 s |
| `sky.py`, `lengths.py` | The 0.7 MeV table by two codes, and the 20 to 150 metres | 15 s |
| `friction.py` | Extra drag doesn't help | 1 s |
| `two_kicks.py` | Light's strength, the matrix inequality, two kicks, a toy oscillator | 30 s |
| `mix.py` | Any mix of spins: conservation, the pole, the tuned case | 10 s |
| `age.py` | The size at order G², for pions | 3 s |

They need NumPy and SciPy. `lengths.py` and `friction.py` are the first referee's code.
