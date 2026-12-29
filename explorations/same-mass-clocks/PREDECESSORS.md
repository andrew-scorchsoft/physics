# What our earlier work settles

D259 · 29 December 2026 · Claude Code agent, audit of previous failures

Read from this repo only. I did not reopen the papers it cites. Labels are PROVED, NUMERICAL, CONJECTURE, FALSE and KNOWN.

**In short.** Within the assumptions below, a steady body's far field is fixed by its total energy, quiet or vibrating. The files read do not calculate how the *probe* disturbs the source. That response can depend on internal frequencies at fixed mass.

## 1. What is settled

| Result | Assumptions (INPUT in bold) | What it leaves open |
|---|---|---|
| **Quiet charge equals total energy.** Stress averages cancel, so the mean scalar charge is $M$, walls included. [SOURCE](../oscillating-phase/SOURCE.md). KNOWN: the repo's [search](../oscillating-phase/GEOMETRY-SEARCH.md) cites 1009.2520v1, Eqs. 1–9 | **Metric, massless scalar, coupling to the trace.** Linear order, steady or time-averaged, all stresses counted | Finite range, self-gravitating bodies, couplings that differ by species, short times |
| **Equal mass, equal clocks.** Outside a sphere in vacuum both preparations give the same Schwarzschild field. [README](../oscillating-phase/README.md). KNOWN | **Einstein's equations.** Spherical source, same exterior mass, test clocks | Clocks heavy enough to disturb the source |
| **Wave power has the wrong shape.** Drops across $r,2r,4r$ have ratio at least 4. An inverse-distance law gives 2. [ATTACK](../oscillating-phase/ATTACK.md), R631. PROVED | **Flat space, free fields.** Outgoing or decaying waves only, full-sphere average, positive response diagonal in mass and frequency | Incoming or vacuum fields, rectifiers, bound modes, indefinite responses |
| **One conformal scalar does not bend light.** [GEOMETRY](../oscillating-phase/GEOMETRY.md), R635. Conditional | **Common mass scaling and a prior light cone** | A tensor sector |
| **Static exchange of positive weight attracts,** and its outer force cannot fall too slowly. [HALO](../clock-mode-transfer/HALO.md). PROVED | **Positive Yukawa weights,** compact source | Passivity in time alone does not give this sign |
| **A clock record does not fix a force.** [FIELD](../common-modes/FIELD.md), R603. FALSE without a shared coupling | Separate source species allowed | A shared coupling restores a bound |
| **Only a massless spin-2 field keeps an exact finite-time energy record.** A massless scalar does so on average. [record](../unerasable-energy/record/REPORT.md), Theorems 3–4. PROVED as written, no fresh referee; helicity 3 and above is only a sketch | **Flat 3+1 space, finitely many linear Lorentz-covariant fields coupled only to total stress** | Why matter couples that way |
| **Kinds of energy respond alike at first order.** [conversion](../unerasable-energy/conversion/REPORT.md). PROVED | **Local position invariance** | Item 9 says second-order shifts, "polarisation, tides", may depend on kind |
| **A shared vacuum geometry does not fix the dynamics.** [BRIDGE](../shared-geometry/BRIDGE.md), [SELECTION](../histories-select-geometry/SELECTION.md). Counterexample | Two response laws matched on vacuum and one calibration | Which extra principle selects Einstein's |

No row derives the metric, the light cone, the massless field or universal coupling from vibrations.

## 2. Errors and overreach

I found no wrong number among those I recomputed. By hand I checked the main G45 benchmarks. A [script](predecessors_check.py) covers the rest of this section and the star values in section 4. Four statements are easy to stretch.

1. **The wave-power proof does not cover a ground state.** Its fields have no incoming part, but vacuum fluctuations do. The simplest case can be closed. For a weakly coupled monopole with gap $\omega_0$ and coupling $d$, second-order perturbation theory gives (units $\hbar=c=1$)
$$\delta\langle\phi^2(r)\rangle=\int_{-\infty}^{\infty}\frac{d\xi}{2\pi}\,\frac{2d^2\omega_0}{\omega_0^2+\xi^2}\,\frac{e^{-2r\sqrt{\xi^2+m^2}}}{(4\pi r)^2}.$$
Every term is positive and falls at least as fast as $r^{-2}$, so the factor of 4 survives. For $m=0$ the far field is $d^2/(16\pi^3\omega_0r^3)$. **It depends on the internal frequency at fixed mass,** but has the wrong shape for gravity. Direct perturbation theory agrees to ten digits at three radii. Multipoles 0 to 3 gave a smallest ratio of 4.31 on the grid tried. Status: short derivation, NUMERICAL check, no referee. It assumes a probe that responds to $\phi^2$.
2. **"Even a perfect measurement sees no change"** ([README](../oscillating-phase/README.md)) needs its stated conditions: spherical source, vacuum outside, equal mass, test clocks. A real clock raises tides on the source.
3. **"Scalar charge equals energy"** is a linear statement about averages. It is not a theorem about neutron stars or finite-range forces.
4. **Common mass scaling** in GEOMETRY is chosen. It cannot be cited as an explanation of universality.

## 3. Do not repeat

- Outgoing wave power, or a positive local square of it, as the source of $1/r$. FALSE (R631, R632).
- A quieter line as proof of a slower clock, or of lost energy. FALSE (R593, R603).
- Vibration energy as a halo. It cannot exceed [the reservoir](../bound-energy/README.md).
- Random jumps in time as the cause of time dilation. The slowing grows as frequency squared, so it is not universal ([dead ends](../wave-1/t05-101/DEAD-ENDS.md)).
- Redshift as "being watched", or gravity from a noisy classical go-between, without facing the clock and heating limits already found.
- Area laws, state counting or graph cuts as a source of Newton's constant. They leave [the receiver's response](../gravity-from-information/exchange/RESPONSE.md) free.
- Energy records plus free conversion as a derivation of Einstein's gravity. FALSE as worded (R581).
- One [universal extra force](../one-force/) for galaxies.

## 4. Tides, sum rules, modes and positivity

| Where | What it has | Status |
|---|---|---|
| [ligo/tidal](../ligo/tidal/README.md), R48 | Least tidal deformability at maximum mass: 2.174, 8.543 and 22.920 for squared sound speed capped at 1, 1/2 and 1/3 of light's. I reproduced the values for the linear equation of state, not the claim that they are minima | NUMERICAL values, CONJECTURE as floors |
| Same | About 470 or more for a 1.4-sun star at cap 1/3, with fast changes of matter. Slow changes allow 34 to 42 | NUMERICAL |
| [Its dead ends](../ligo/tidal/DEAD-ENDS.md) | A limit on compactness alone gives no tidal floor | Settled there |
| [T15-23](../thousand-directions/territories/T15.md) | A static Love number at least $2/\pi$ times integrated absorption | Idea, not started |
| T15-22 | Positive static Love numbers for fluid stars | Idea, not started |
| T15-21, T15-24, T15-26 | Compactness–tide relations, causality and dynamical tides, a ceiling on mode frequency | Ideas |
| [quiet-tests](../quiet-tests/LOOPHOLES.md) | Diagonal responses obey positive sum rules. A cross response can have zero total strength | Repo result |
| [HALO](../clock-mode-transfer/HALO.md) | Positive static exchange | PROVED |

T15 is part of a retired ideas list. Use it as a pointer only.

Two outside works are cited here on nearby ground. I have not opened either. [arXiv 2611.33285](https://arxiv.org/abs/2611.33285) is described in [noisy-shear](../noisy-shear/PRIOR-WORK.md) as treating passive bodies in the static Love problem. [Zenodo 25658866](https://zenodo.org/records/25658866) is described in [all-caps](../all-caps/LITERATURE.md) as a one-sign argument for tidal deformability. Open both before claiming a tidal sum rule or sign.

## What this points to

Fix $M$ and the shape, then change the internal frequencies. The first place to look is the source's response to the probe: static polarisability, tides and their frequency dependence. This would be a small extra effect. It would not explain the universal $1/r$ law, which the results above take from an assumed massless field or from Einstein's equations.
