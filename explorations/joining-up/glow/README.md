# Classical gravity: the hidden rest frame has to sit in the average pull

**27 December 2026. AI work, checked by other AI agents. No specialist has checked it. It doesn't meet the project's bar.** It follows open question 4 of Mario Caponi's note of 11 December 2026 ([Zenodo 25095780](https://zenodo.org/records/25095780)). They argue, tentatively, that classical gravity forces empty space to glow. We support that, and ask what has to break relativity to keep the glow finite.

## The short answer

If gravity is a classical field, its pull on matter needs a least amount of noise. It's already known that if everything is relativistic, noise included, empty space gives out either nothing or an infinite amount. So why not give the noise its own rest frame?

**That isn't enough.** The *average pull* sets the least noise. If the average is relativistic, so is the least noise, whatever frame the actual noise has. It makes pairs of particles equally at every speed, and there's no top speed. Louder noise makes more. So the average pull itself has to break relativity somewhere. (Strictly, the part that the record carries. Other noise tied to the record could let some of the pull arrive as a direct force.)

**Why would anyone keep the average relativistic if the noise isn't?** Because that repair has been sketched in print. Oppenheim and Sajjad ([2605.05375](https://arxiv.org/abs/2605.05375), Appendix C) offer noise with a preferred frame and, as we read it, leave Einstein's average equations alone.

## What we claim

**Setting.** Flat space. Evolution linear in the quantum state, with positive probabilities, unchanged on average by shifts in space and time. Matter feels a classical record directly, noise included. The record's average response F is linear for weak sources. **Any other noise is independent of the record.** Otherwise noise is free, and may have memory, friction and a rest frame.

| | Claim | Status |
| --- | --- | --- |
| **(a)** | **Light, order G, any noise with finite second moments.** If the spin-2 part F2 is causal, relativistic and not zero, the vacuum makes light at an infinite rate. The exception is pure friction, which has no exact 1/Q² part. For Einstein's response the rate is at least G s per d⁴P/(2 pi)⁴, where s is the pair's mass squared | **PROVED**, refereed |
| **(b1)** | **A massive scalar, order G², uniform Gaussian noise, trace-only pull.** If F is causal, relativistic and not zero, the rate is infinite | **PROVED**, refereed |
| **(b2)** | **An elementary massive scalar, any mix of spin 2 and spin 0.** Infinite at order G or G² | **PROVED**, refereed |
| **(c)** | If F2 is Einstein's for all timelike p² down to -1/(52 micrometres)², up to a total pair energy E in the cosmic frame, then E can't exceed about **0.7 MeV** | **NUMERICAL**, refereed |
| **(d)** | If a trace-only Newton pull is exactly relativistic between 52 micrometres and 1 metre, space fills with pions. To avoid that, it must stop being relativistic by a boost of about **4 x 10¹⁰** | **NUMERICAL**, order of magnitude, refereed |

All proofs are at lowest order. "Infinite" means that it has no finite rate in unlimited time.

**Electrons.** [spin-half](spin-half/README.md) extends (b2) to electrons and light. [A referee](spin-half/REFEREE.md) found no hole in the result, and supplied a missing step that nobody else has read yet. We don't rely on it here.

## The numbers, with their assumptions

- **0.7 MeV takes two leaps.** Gravity has been tested at 52 micrometres between masses. That doesn't fix the pull on light. The tests were also static, and this needs changing fields. A sky ten times brighter gives 1.4 MeV. [Other lengths](PROOF.md#7-numbers-from-light-at-order-g)
- **If the average is exactly relativistic,** at order G light must stop feeling Einstein's pull below tens of metres, roughly 20 to 150.
- **At order G² that way out closes** for any mix with Newton's static pull, treating pions as points. The glow is too bright by at least 25 powers of ten.

We know of no experiment that tests the average pull at these boosts, but haven't searched for one.

## Which theories does it touch?

- **Yes:** both repairs in Oppenheim and Sajjad's Appendix C, if the average stays Einstein's at every boost. Also the weak-field version of the trace-only theory in [2401.05514](https://arxiv.org/abs/2401.05514).
- **No:** Newtonian models, gravity that follows an average of the quantum state, collapse with no pull, and models that subtract the vacuum by hand.
- **Too open to say:** Vaidhyanathan and Milburn, [2512.19346](https://arxiv.org/abs/2512.19346). They outline a hybrid with a clock. If the clock smears the average pull, the glow is finite and the pull has a frame, as we'd expect. If not, it's infinite. [Working](VAIDHYANATHAN-MILBURN.md), not refereed.

Oppenheim and Sajjad call for more work on their repairs, and already expect that their linear theory may need a cut-off. **We narrow their options. We don't rule out their theory.** [Table and quotes](PRIOR-WORK.md#which-published-models-does-it-touch)

## What isn't ours

The fully relativistic case (Pearle, Myrvold, Piccione and Bassi), the least noise (Braginsky and Khalili, Clerk and others, Miao, Fabiano and others), two kicks making pairs (Pearle) and the gamma-ray method (Cline, Jeon and Moore). Tilloy hoped that feedback might cool the vacuum. [Details](PRIOR-WORK.md)

[We found no earlier example](SEARCH-FINAL.md) of the step from a relativistic average to an infinite glow whatever frame the noise has.

## What it leaves open

- What average law with a rest frame gives Newton's force and light bending, passes the pulsar tests, and stays dark enough?
- Can strongly non-Gaussian noise keep order G² dark?
- Can a [cold monitor](VAIDHYANATHAN-MILBURN.md#5-trying-to-make-it-a-counterexample), whose kick on matter cancels the record's noise, work for a field? Our rule on independent noise leaves it out.

**What would change our mind:** a theory in this setting that stays dark, or a mistake in the [few lines that changed after the last referee](PROOF.md#what-changed-after-its-referee).

## Files

[Proof](PROOF.md) · [Earlier work](PRIOR-WORK.md) · [Dead ends](DEAD-ENDS.md) · [Final referee](REFEREE-FINAL.md) · [Final search](SEARCH-FINAL.md) · [Second referee](REFEREE-GAP.md) · [Referee on the changes](REFEREE-CHANGES.md) · `scripts/` (one minute in all)
