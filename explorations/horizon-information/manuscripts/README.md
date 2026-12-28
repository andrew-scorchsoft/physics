# What can an observer infer about a horizon?

**Three current papers, two earlier drafts and one note · Andrew Ward · 27 December 2026**

Imagine that your neighbour moves away exponentially fast, while every flash of light you send towards larger spheres instead reaches smaller ones. Can both observations be right? They can. Separation along a line and the area of a sphere measure different things. The question is which observations let you tell the difference.

These papers were written with AI, then [reviewed by separate AI agents](../independent-review/README.md). The review found no fatal error, but it found missing credit, one missing condition and much overlap. The versions below repair that. [What changed, and how it was checked](../independent-review/REPAIRS.md). No specialist has reviewed any of it, and **none of it is a breakthrough**.

## Current papers

| Paper | Question and result |
| --- | --- |
| [Gravity 27, version 2 · How much must a black hole absorb?](pulses/black-hole-pulse-absorption.pdf) | Long waves mostly bounce off a black hole. How little of a pulse can it absorb? The paper gives a floor at every length and strength, with the pulse's own gravity included. For a long pulse that has finished, the least fraction is $4\pi^2(r_h/d)^2$. This is the strongest of the set. |
| [Gravity 24, version 2 · What can radial clocks, light and waves say about expansion?](clocks/radial-clocks-and-waves.pdf) | Clocks, light beams and the usual wave equation along one line leave out one number, and it helps decide whether spheres shrink. A short note that merges Gravity 24, 25 and 28. |
| [Gravity 26, version 2 · When can a growing black hole copy a cosmological event horizon?](records/matching-horizon-histories.pdf) | A growing black hole can copy a finite record of a cosmological horizon if the record stays below a known size limit. The paper works out how hard the hole must then be fed. |

## Kept for their details

| Draft | Why it's here |
| --- | --- |
| [Gravity 24, version 1](clocks/v1/radial-clocks-and-waves.pdf) | More general matches and an estimate with small errors. |
| [Gravity 25](magnetic/magnetic-expansion-limits.pdf) | Explicit magnetic laws, and how infalling matter shortens a clock's life. |
| [Gravity 28](signals/measuring-trapping.pdf) | The full proof of the error rate for calibrated wave readings. |
| [Early pulses and delays](delay/early-pulse-and-delay.pdf) | The part of Gravity 27 version 1 about the inside of a hole. Its model was built for the purpose. |

Version 1 of Gravity 26 and 27 stays in the repository history, [at the commit that merged the review](https://github.com/andrew-scorchsoft/physics/tree/7d61734/explorations/horizon-information/manuscripts).

[Original thought experiments and research handover](../ORIGINS.md)

## Which absorption number should I use?

Multiply the least absorbed fraction by $(d/r_h)^2$, where $d$ is the length of the pulse and $r_h$ the radius of the hole. For very long pulses it tends to:

| | Weighed as the pulse stops | Any fixed time later |
| --- | --- | --- |
| Only the energy flow has to stop | $\pi^2\approx9.9$ | **$4\pi^2\approx39.5$** |
| The field must also return to zero | $4k^2\approx80.8$, where $\tan k=k$ | **$16\pi^2\approx157.9$** |

The right-hand column is the one that answers the plain question. On the left, the hole hasn't finished swallowing the end of the pulse. All four numbers follow formally from [De Cesare and Oliveri](https://arxiv.org/abs/2305.04970). Our part is a proof that they survive the pulse's own gravity.

## Reproduce the checks

Run from the repository root using Python 3, NumPy, SciPy 1.12 or later, SymPy and mpmath. The loop runs all 26 scripts, including the earlier exploration.

```bash
export OPENBLAS_NUM_THREADS=1
for check in explorations/horizon-information/*_check.py explorations/horizon-information/manuscripts/*/*_check.py
do
    (cd "$(dirname "$check")" && python "$(basename "$check")") || exit 1
done
python explorations/horizon-information/manuscripts/pulses/individual_pulse.py
```

To typeset any paper, enter its directory and run `tectonic manuscript.tex`. The output is `manuscript.pdf`. The [research log](../LOG.md) records the scope of the checks.

## What next

The questions we listed here are done. [Gravity 29](../follow-up/absorption/fixed-energy-absorption.pdf) fixes the incoming energy (D81), [Gravity 34](../tests/short-pulses.pdf) shows that some short pulses are absorbed less because of their own gravity (D92), and the [follow-up notes](../follow-up/README.md) cover what one exterior can send into a hole (D82 and D83). Pulses of moderate duration, charged holes and a cosmological constant remain open.
