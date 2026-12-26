# Using LIGO's public data on our own ideas

We tested five ideas from the list against public gravitational-wave results on 26 December 2026, then followed up the strongest one. AI agents did the work and refereed it. **No human specialist has checked any of it.** This is separate from the [search for odd patterns](../data-anomalies/README.md), whose hidden half we left alone.

**The best result is a draft paper: [Heat in solids and the two-constant theory of postquantum gravity](classical/paper/note.pdf)**

| Folder | The question | What we found |
| --- | --- | --- |
| [classical](classical) (T05-16) | What does LIGO leave for gravity that isn't quantum? | If its noise is equally strong at every scale, LIGO's limit means every solid should give off at least 580 watts per kilogram. Cold copper shows less than 10⁻¹⁰. A 2025 sodium experiment disagrees too, by about 640. The theory's authors expect the noise to change with distance. The idea we started with was false. |
| [blur](blur) (T05-112, T05-22) | Can gravity that's blurry at short distances save that theory? | Not by itself, if waves and still fields share one noise strength at each wavelength. |
| [running](running) (T05-113) | Can noise that changes with distance save it? | Not by itself, if gravity works normally inside atomic nuclei. Nobody has tested that, and most of the argument was already known. |
| [any-classical](any-classical) (T05-130) | Can any gravity that isn't quantum avoid heating matter? | Stopped. The main argument was published in 2014, and today's heat limits are about 20 powers of ten short at distances where gravity has been measured. |
| [tidal](tidal) (D04) | How hard to squeeze can a star be? | A map of how fast sound must travel before small, dense twin stars can weigh 1.4 suns. It could make a short note, for one family of matter. |
| [corrections](corrections) (T15-25, T15-48) | Do LIGO's limits on changes to Einstein's gravity mean anything? | The first is undecided, but a published formula seems to be used outside its range. The second was false as worded. |
| [moonshot](moonshot) (T15-45) | Would a horizon made of equal steps show up in the loudest merger? | We predicted a pulse, and a separate agent found none. That rules out one version. We also proved a limit on which models make sense. |

## Where to pick this up

**We've stopped the heat work.** It can't reach distances where gravity has been measured. Every open question is in [IDEAS.md](../../IDEAS.md), so a fresh session can start there. These come from this work, or bear on it most:

- **Can a non-quantum gravity obey relativity at all?** This is the strongest route. Start with T05-114 and T05-116, then read [the relativity proof](../wave-1/t05-34/README.md) and T05-107. Another session has been working near here, so run `tools/active.py` first.
- **Which ways out are left?** Friction (T05-125, T05-134), a lag in gravity's pull (T05-131), and the one model that passes our tests (T05-133).
- **Do the planned lab tests need a third body?** (T05-132)
- **One loose end to check.** A published formula may be out by a factor of two (T05-135).

T05-131 to T05-135 haven't been scored.

## Before anyone relies on this

- **The corrections work disputes a published paper.** A [draft comment](corrections/COMMENT-DRAFT.md) is written, and it hasn't been sent. No specialist has checked it.
- **We used published limits and samples for most of this.** Only the moonshot searched the detectors' own recordings.
- **Several first claims were wrong.** They're still in the notes, marked FALSE.

The claims are R44 to R49, R68, R71 and R92 in [RESULTS.md](../../RESULTS.md), and the predictions are P06 to P08, P10 and P13 in [PREDICTIONS.md](../../PREDICTIONS.md). The scores for the ideas this work raised ([first round](scores.json), [second round](running/scores.json)) came from agents that didn't propose them.
