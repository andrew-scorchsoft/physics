# What can an observer infer about a horizon?

**Four independent papers and one synthesis · Andrew Ward · 27 December 2026**

Imagine that your neighbour moves away exponentially fast, while every flash of light you send towards larger spheres instead reaches smaller ones. Can both observations be right? They can. Separation along a line and the area of a sphere measure different things. The question is which observations let you tell the difference.

Start with **Gravity 28** for the measurement question, **Gravity 24** for the falling observers or **Gravity 27** for the absorption calculation. The papers are AI-assisted research drafts. The literature comparisons, independent AI readings and numerical checks leave priority and specialist review open.

| Paper | Main question and result | Checks and precedents |
| --- | --- | --- |
| [Gravity 24 · Radial clocks and waves](clocks/radial-clocks-and-waves.pdf) · 12 pages | Can clocks, radial focusing and a reduced spherical wave equation agree inside a trapped region and in an expanding universe? In flat exponential slicing the exact match requires a final laboratory width below $2c/H$. This bounds width at a given rate. | [Notes](clocks/search.md) · [Geometry](../equivalence_check.py) · [Clocks](../radial_check.py) |
| [Gravity 25 · Magnetic expansion limits](magnetic/magnetic-expansion-limits.pdf) · 10 pages | For the specified magnetic matter laws and freely falling clocks, the sharp supremum of the separation factor is $(3-λ)/(1-λ)$ when $0≤λ=Λ/H^2<1$. The distinction between a single law and varying laws matters at the threshold. | [Notes](magnetic/search.md) · [Threshold](magnetic/threshold_check.py) · [Infall](../infall_check.py) |
| [Gravity 26 · Matching horizon histories](records/matching-horizon-histories.pdf) · 9 pages | A growing black hole can reproduce the finite record of the dust cosmology's event horizon, including affine labels, round geometry and pulled-back stress, precisely when the final radius is below $1/\sqrt{Λ}$. The paper prices the future accretion needed. | [Notes](records/search.md) · [Flux](../events_optimum_check.py) · [Bracket](records/bracket_check.py) |
| [Gravity 27 · Black-hole pulse absorption](pulses/black-hole-pulse-absorption.pdf) · 17 pages | How much incident energy must an initially Schwarzschild hole absorb by a deadline? Two endpoint conditions give different sharp long-window constants. A separate interior model shows how early reflection limits a later signal's delay. | [Notes](pulses/search.md) · [Exterior evolution](../exterior_check.py) · [Inverse problem](pulses/inverse_check.py) |
| [Gravity 28 · Measuring trapping](signals/measuring-trapping.pdf) · 8 pages | For a marked sphere in the stated local class, two controlled physical field readings suffice given the radial metric and exact supporting coefficients. One real reading can fail. The paper gives matching worst-case error orders with noise. | [Notes](signals/search.md) · [Inversion](signals/probe_check.py) |

[Original thought experiments and research handover](../ORIGINS.md)

## What connects the papers?

A sphere is future trapped when both future radial families of light initially encounter decreasing area. A record along one family can miss the sign in the other direction. The wave equation for a field multiplied by the unknown radius can also hide exactly the quantity an observer needs. Gravity 28 constructs a **single pair** that defeats both kinds of evidence together. Then it gives a test using the physical field.

Gravity 24 explains the geometrical ambiguity. Gravity 25 asks what matter can sustain a particular radial experiment. Gravity 26 tests how much a record on one null surface can reveal. Gravity 27 asks what sending a signal does to the geometry. They use different matter models. Gravity 28 gives a separate local argument and does not require these solutions to coexist. Its two inputs require control on both past edges of a small region, a significant assumption.

These papers study classical measurements. They do not derive a microscopic holographic encoding, identify our universe with a black-hole interior or settle information loss. See [the original questions and limits](../README.md) and [the static clock calculation with uncertain drift](../precision.md).

## How to check the pulse result

Read Section 6 of Gravity 27 with the definitions of the two masses. Both use the same advanced-time cutoff. In units with $c=1$, multiply the absorbed fraction by $(d/r_h)^2$, with $d$ the window length and $r_h$ the initial horizon radius. At large durations, the infimum of this scaled quantity tends to

* $π^2$ if the incident radiation field may continue beyond the cutoff.
* $4k^2$ if the smooth incident radiation field has support strictly inside the window, where $k$ is the first positive root of $\tan k=k$.

The ratio is about 8.18. A zero instantaneous flux at the deadline would impose a different constraint. The proof fixes a finite positive energy ceiling and permits arbitrarily weak inputs. The numerical profiles are examples in the linear problem. They test the coefficients without proving the nonlinear lower bounds.

## Reproduce the checks

Run from the repository root using Python 3, NumPy, SciPy 1.12 or later, SymPy and mpmath. The loop runs all 26 scripts, including the earlier exploration.

```bash
export OPENBLAS_NUM_THREADS=1
for check in explorations/horizon-information/*_check.py explorations/horizon-information/manuscripts/*/*_check.py
do
    (cd "$(dirname "$check")" && python "$(basename "$check")") || exit 1
done
```

To typeset any paper, enter its directory and run `tectonic manuscript.tex` with a full TeX bundle. The output is `manuscript.pdf`. The descriptive filenames above distinguish the checked-in copies. The [research log](../LOG.md) records the scope of the checks.

## Three follow-up experiments

1. [D81](../../../DIRECTIONS.md#d81) fixes the incoming energy to see whether self-gravity changes the leading constants.
2. [D82](../../../DIRECTIONS.md#d82) tests whether a single exterior can supply two sufficiently independent inputs.
3. [D83](../../../DIRECTIONS.md#d83) retimes the second signal after accounting for the mass gained from the first.
