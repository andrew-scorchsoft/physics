# Where does non-quantum gravity's hidden rest frame have to show?

**Merged into [glow](../glow/README.md), which is the version to use. Statements marked FALSE below were wrong.**

**27 December 2026. One AI agent's work on direction D21. No referee and no specialist has checked it. It doesn't meet the project's bar.**

## The short answer

D21 asked: if gravity isn't quantum but does drag space round a planet, how badly must it break relativity, and does that clash with data?

1. **Hiding the rest frame in the noise isn't enough.** Suppose light feels gravity only through a classical metric, and the *average* pull is Einstein's, the same for every observer. Then empty space makes light, however the noise and the disturbance of matter are arranged. Louder noise makes more light, not less. With unlimited time the amount is infinite.
2. **So the average pull itself must have a rest frame, and we can say where.** The gamma-ray sky sets the limits below. **FALSE as an inference from this proof alone:** a relativistic average that leaves Einstein's below tens of metres was still a way out.
3. **There's no clash with anything measured.** Nobody has tested the average pull on light at these lengths and speeds. The way out stays open, but it's narrower than "put a frame in the noise".
4. **The effects D21 first listed are hopeless at measured lengths.** They miss today's limits by 20 to 30 powers of ten.

## The numbers

Take pairs of light rays that pull on each other as Einstein says, for wavelengths (divided by 2 pi, seen in the pair's own rest frame) down to the length in the first column. The second column is the highest total energy, measured in the cosmic rest frame, at which that can stay true. Status: NUMERICAL.

**Two corrections.** "It must fail above" is too strong: Einstein's response can't hold over the *whole region* up to that energy. The first column is c divided by the frequency of the metric's disturbance. The light's own wavelength over 2 pi is twice that, so the sentence above is FALSE on that point.

| Einstein's pull on light holds down to | It must fail above | Which is a boost of |
| --- | --- | --- |
| 52 micrometres | 0.7 MeV | 2 x 10^8 |
| 1 mm | 22 MeV | 1 x 10^11 |
| 10 cm | 5 GeV | 3 x 10^15 |
| 1 m | 80 GeV | 4 x 10^17 |

If the average law is **exactly** the same for all observers, only the age of the universe limits the light made. Then light must stop feeling Einstein's pull at lengths below **about 70 metres** (35 to 140 for different cuts on how long a pair may take to form). **FALSE as quoted:** the honest range is tens of metres, roughly 20 to 150.

The table moves little if we got the sky wrong. A sky ten times brighter raises 0.7 MeV to 1.4 MeV.

## Why, in plain English

A classical field that pulls has to keep a record of what pulls it. Keeping a record costs noise, in the field or in matter, and the pull itself sets the least amount. That noise shakes empty space hard enough to make pairs of photons. If all observers agree on the average pull, they all find the same least noise, so pairs come out at every speed there is. A rest frame in the noise can only add to that.

## What it joins

| Result | What it gives |
| --- | --- |
| R82 and [wave 1](../../wave-1/t05-34/PROOF.md) | Relativistic classical gravity can't bend light or drag frames, so there must be a rest frame. Also the proof that a relativistic average law can't stay dark |
| R92 | Noise plus kicks has a floor set only by the average pull. We use it for light, not atoms |
| [Quiet vacuum](../../quiet-vacuum/escape/REPORT.md) | The glow of empty space with a Newton-only pull. It had one cut-off for everything, and concluded that a rest frame makes the glow harmless |
| R98 | The hint that boosts, not short distances, are where a hidden frame shows. The maths isn't used |

None of these says where the frame must sit. The new step is to separate the *wavelength* from the *boost*. R71 and R85 turned out not to help.

**The method isn't ours.** Cline, Jeon and Moore did the same for "ghost" fields in 2003, with the same gamma-ray sky, the same two cut-offs and the same limit on forming time. See [PRIOR-WORK.md](PRIOR-WORK.md).

## Who it's for

People who build classical gravity. Oppenheim and Sajjad (2605.05375, appendix C) offer a rest frame in the noise as one repair for frame dragging, and say that searches for broken relativity "are insensitive" to it. Our result says that repair also needs the average law to stop somewhere, and at what energy. If they already treat their theory as a rough one that fails above about 0.7 MeV and below about 50 micrometres, nothing here hurts it.

## Weakest points

- **It needs Einstein's average pull where nobody has looked:** light on light, changing in time, at huge boosts. Gravity has been tested at 52 micrometres only for slow masses.
- A relativistic theory could drop Einstein's pull on light below 70 metres and keep Newton's for masses, by adding an extra scalar pull tuned to fill the gap. That's ugly but not excluded here.
- It assumes that matter feels gravity only through the classical metric, and that the theory is linear in the quantum state. Gravity that follows an average escapes.
- Lowest order in the strength of gravity, around flat space.
- The step from "Einstein's law for static fields" to "for these fast-changing ones" is an assumption unless the average law is exactly relativistic.

## What it leaves open

- How strong is the light bent by light, or by fast matter, in any proposed classical theory with a rest frame? Its authors would have to choose where the average law stops.
- Can a classical theory be written down whose average law has a rest frame, passes the tests of preferred frames in pulsars, and has a cut-off in the allowed range? We know of none.

## Files

[PROOF.md](PROOF.md), [PRIOR-WORK.md](PRIOR-WORK.md), [DEAD-ENDS.md](DEAD-ENDS.md). Scripts: `rate.py` (the glow, two ways), `sky.py` (the table), `longwave.py` (the effects that are too small).
