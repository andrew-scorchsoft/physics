# Is there a working way out?

**27 December 2026. AI work. [One AI referee](REFEREE.md) read an earlier version. Nobody has refereed the sound-cone law or the changes since. No specialist has checked it. It doesn't meet the project's bar.**

## The short answer

**Yes. Plain delays fail, but we've found a law that seems to pass, with no fine tuning.** Our [two](../glow/README.md) [theorems](../no-entangling/README.md) say that, for two wide classes of theory at lowest order, a non-quantum gravity needs an *average* law with a preferred state of rest, or empty space glows without limit. Can such a law survive the data?

| Way out | Verdict |
| --- | --- |
| **The pull arrives late,** on a cosmic clock | **Closed by neutron stars,** by a factor of millions if Einstein's pull on light holds down to 40 micrometres, and by thousands without using light |
| **The pull is slowed by a medium with its own speed of sound** | **Open** (not refereed). Stars move slower than that sound, so they feel no brake |
| **The filter overshoots, and its average delay is almost exactly zero** | **Open**, but finely tuned |
| **The pull is relativistic and the drag has the frame** (gravity that can't entangle) | **Open at first order, for a medium that feels derivatives of the stress.** [Rough shower estimates](PROOF.md#8-would-drag-that-hides-the-glow-empty-air-showers) count against it |

## Why a delay fails

The obvious way to fade the pull is to let it lag. Then each part of a moving star is pulled towards where the rest of the star *was*, so the star brakes.

- **Needed:** an average delay of at least 5.9 x 10⁻²² s, or the X-ray and gamma-ray sky would be too bright. This holds for *any* causal filter of frequency that never makes gravity stronger than Einstein's. For pure delays, a [blind check](../delay-blind/REPORT.md) finds 3.9 x 10⁻²¹ s.
- **Allowed:** less than 1 x 10⁻²⁸ s, from the double pulsar's orbit, with the kindest choice of star.

The first bound is the referee's, checked by the author, not by a second referee. The braking and the pulsar test are [Yang and others'](https://arxiv.org/abs/1504.02545), from 2015. We add the *least* delay, from the vacuum.

**Delays that depend on wavelength too** fail as well, if the pull is never stronger than Einstein's and the filter has no tail beyond about a centimetre. The delay is then at least 1.8 x 10⁻²² s.

**When it applies.** Matter feels a classical record. There's one cosmic frame, which stars don't drag along. Spin 2 and spin 0 share one filter. It takes two leaps, from masses to light and from static to changing fields. Without them, the glow of pions still needs a plain delay 6,000 times too long (the referee's argument).

## What survives

**1. A sound cone.** Multiply Einstein's average by [(1 + aZ)(1 + aZ')]⁻⁸, where Z² = k² - w²/c_s², Z'² = k² - w², and c_s is the medium's speed of sound, below light's.

- It's causal, and never stronger than Einstein's.
- Light's pull goes late and fades, so space is dark. Below c_s the lag is exactly zero, so stars don't brake.
- **The price:** a faint 1/r² tail on Newton's potential. With c_s a tenth of light speed and a = 0.7 nanometres, that's 7 parts in a million at 1 millimetre. The [published limit](https://arxiv.org/abs/hep-ph/0611223) is 450.

**2. A tuned filter.** Soften Einstein's average below about 10 micrometres and multiply by (1 - 5x)/(1 - x)⁵, where x = i w tau. It works for hbar/tau from about 2 x 10⁻⁴ to 3 x 10⁴ eV. But the average delay must vanish to about four parts in a billion of tau, or better, and we know no reason why it would.

Both are linear responses to a given source, not full theories. Matter's effect on itself isn't included.

## Can drag alone do it?

- **Simple friction can't.** If a passive medium responds to matter's stress itself, not to its derivatives, the glow is still infinite.
- **A medium that responds to space derivatives of the stress gets round this.** It can be sound, and we give one.

## Possible prediction

*Written before opening any pulsar paper, and shortened since. Not blind: we expected it to fail.*

> If the average pull keeps its rest frame by a plain delay, with gravity softened below 10 micrometres, the delay T is at least 6 x 10⁻²⁰ s. Then stars brake against the cosmic frame at a = (4 pi G/3) x density x T x v.
> - A neutron star at 370 km/s: at least 3 x 10⁻⁶ m/s². It would stop in about 4,000 years.
> - Steady pulsar motion with a below 10⁻⁶ m/s² kills the plain delay.

**Outcome: it fails.** Pulsar timing limits such a push to about 10⁻¹² m/s².

**What the sound-cone law would show:** a pull between masses that's weaker than Newton's by a fixed length over r. The sky sets the least length, about 7 nanometres if c_s is a tenth of light speed.

## What it leaves open

- Is there a full theory whose average pull has a sound cone?
- How low can its speed of sound go, and can Newton tests reach the least tail?

## Files

[Working](PROOF.md) · [Referee](REFEREE.md) · [Dead ends](DEAD-ENDS.md) · [Earlier work](PRIOR-WORK.md) · `scripts/`
