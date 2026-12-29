# The frozen rule in four dimensions

*28 December 2026. One AI tester with new code, who didn't build or referee the rule. No specialist has checked this. The rule, the cases and tests F1 to F3 were frozen in [the README](../README.md) first, and the extra tests in [KILL.md](KILL.md) before any run.*

> **Added 29 December 2026, after [the referee's report](../referee-3/REPORT.md).** The numbers here hold up in a second program. Two conclusions were too strong. At density 1 the rule loses to one kernel with the average mass, so "it works in four dimensions" needs its conditions. And the judge wasn't wrong that noise outlasts the signal: that's true for a receiver that reads before twice the switch time, and this report is right for one that waits longer.

## Verdict

**The rule passes all three tests for a switch in time and a steady drift. It fails for a wall at rest, as expected, and worse than expected.** Flat space, one classical wave, masses rising from 1 to √2 (mass squared 1 to 2, in units of M²).

| Test | Switch in time | Steady drift | Wall at rest |
| --- | --- | --- | --- |
| **F1. Average gets better with density** | **Pass**, slowly. NUMERICAL, density up to 1,024 M⁴ | **Pass**, slowly. NUMERICAL, same range | Shrinks at a fixed time (τ = 8). But at fixed density the average **itself grows** without sign of stopping. NUMERICAL |
| **F2. No exponential noise** | **Pass**, at every time and density. PROVED ([PROOF.md](PROOF.md), not refereed) | **Pass**, from Theorem 15, already refereed. Seen to τ = 20 | Swamped by the growing average. Noise is roughly flat to τ = 18, then we can't say |
| **F3. Beats step by step** | **Pass**, for a blurred source and detector | **Pass**, same | Lasts longer than step by step, but still drowns |

**Three catches.**

1. **It needs a mass well below the grain scale.** With mass × spacing near 1, the average is wrong by more than the signal itself after a switch.
2. **It only works blurred.** Between two single points, the noise after a switch beats the signal at every density.
3. **It doesn't yet beat the lazy rule by much.** Keeping the *old* mass in the kernel for ever gives similar noise until τ of about 15. The frozen rule's average is worse at density 1, then better from density 4 up, by nearly four times at the highest density. It wins on noise only at late times.

## How far the evidence goes

| What | Range |
| --- | --- |
| Average alone | Mass × spacing from 1 to 0.125, to τ = 12/M. From 0.5 to 0.18, to 40/M |
| Blurred webs | Density 1: τ = 8, 12, 16 and 20 (874, 1,707, 89 and 16 webs). Density 4, 8 and 16: τ = 8 only (399, 79 and 11 webs) |
| Single points, switch only | Density 1: τ = 50. Density up to 64: τ = 8 |
| Shapes | One blur (radius 2/M, half-time 1/M), one pair of masses, source and detector at rest |

Density is in units of M⁴, so mass × spacing is density to the power −¼. At density 1 every web fills the whole causal region, so there's no cut-off on boosts.

## F1. The average

We solved the averaged equation mode by mode, with no sprinkling ([avg.py](avg.py), [f1_blur.py](f1_blur.py)). Error is the root mean square of (average − true wave) over the last 4/M, divided by that of the true wave, at τ = 12/M.

| M × spacing | Density | Constant mass | Switch | Drift | Step by step, switch | Old mass kept, switch |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 1 | 0.0037 | 1.76 | 0.68 | 20 | 1.09 |
| 0.71 | 4 | 0.0009 | 0.38 | 0.28 | 18 | 0.79 |
| 0.5 | 16 | 0.0002 | 0.13 | 0.16 | 9.0 | 0.53 |
| 0.35 | 64 | 0.0001 | 0.073 | 0.090 | 3.5 | 0.32 |
| 0.25 | 256 | <0.0001 | 0.044 | 0.051 | 1.4 | 0.18 |
| 0.18 | 1,024 | <0.0001 | 0.027 | 0.028 | 0.62 | 0.10 |

- **The error falls about as density to the −0.4** (−0.37 for the switch, −0.42 for the drift, over the last factor of 16). For one constant mass it falls as 1/density. So changing the mass costs most of the accuracy.
- **It grows with time.** For the slowest mode at mass × spacing 0.25, the late error for a switch goes from 0.14 at τ = 12 to 0.25 at τ = 40, and for a drift from 0.09 to 0.26. The density sets how long the rule stays good. We haven't found a formula for that.
- **K_m's average hides a small massless wave** (E2). Its size is about −0.12 (m × spacing)⁴ at 1, and −0.21 (m × spacing)⁴ at 0.2. It doesn't oscillate, so in the slowest mode it overtakes the true wave in the end, even at one constant mass. A spread-out detector away from the light cone barely sees it. We didn't tune it away, because the rule was frozen.

## F2 and F3. The noise

Simulated by [web.cpp](web.cpp). Signal is the size of the true wave, smoothed over a period. All of it is in [tables.txt](tables.txt) and [cross.txt](cross.txt), with errors, medians and the share of rare webs.

**Density 1.** Noise divided by signal, for the blurred source and detector. Statistical errors are about 2% at τ = 12, 8% at 16 and 15% or more at 20.

| | τ = 8 | 12 | 16 | 20 |
| --- | --- | --- | --- | --- |
| Constant mass, rule K_m | 0.15 | 0.29 | 0.17 | 0.08 |
| **Switch, frozen rule** | 0.21 | 0.24 | 0.79 | 0.69 |
| Switch, old mass kept | 0.40 | 0.34 | 0.97 | 2.0 |
| Switch, step by step | 5.0 | 19 | 520 | 780 |
| **Drift, frozen rule** | 0.18 | 0.28 | 0.36 | 0.53 |
| Drift, step by step | 5.7 | 46 | 430 | 1,200 |
| Wall, frozen rule | 0.36 | 1.2 | 26 | 13 |
| Wall, step by step | 9.3 | 130 | 13,000 | 29,000 |

Each column is a separate run. The switch comes half-way through it, and the drift takes the whole of it.

- **The noise itself doesn't grow.** After a switch it peaks at 0.0022, 0.0022, 0.0015 and 0.0017 in the four runs, then falls. Step by step reaches 0.020, 0.057, 0.42 and 0.95.
- **When noise first passes signal.** Switch: frozen at 13.5 and 11.5 in the two longest runs, and never up to τ = 12 in the others. Step by step at 5.5 to 6. Drift: frozen never up to τ = 20, step by step at 5 to 5.5. The rows with both rules use the same webs.
- **Rare webs don't drive it.** The noisiest 5% supply 15% to 40% of the mean square, and the median is about 0.65 of the root mean square, as for a bell curve.

**Higher density, τ = 8.** Noise divided by signal:

| Density | Switch, frozen | Switch, step by step | Drift, frozen | Drift, step by step |
| --- | --- | --- | --- | --- |
| 1 | 0.21 | 5.0 | 0.18 | 5.7 |
| 4 | 0.13 | 2.9 | 0.07 | 2.9 |
| 8 | 0.09 | 1.4 | 0.05 | 1.5 |
| 16 (11 webs) | 0.08 | 1.0 | 0.03 | 0.9 |

The frozen rule's noise falls roughly as one over the square root of density. **At density above 1 we never see it pass the signal, so we only know that it lasts longer than step by step, not how much longer.**

**The proof.** After a switch the rule has exactly one inserted point, so its noise can grow no faster than τ, at any density and in any frame (Proposition A). If the switch happens at a fixed time and the receiver waits, the noise falls at least as fast as the signal, so the ratio stays bounded (Proposition B). These are PROVED in the sense of a written proof that nobody else has read.

## Single points

One source point, one receiver, density 1, switch at t = 10/M ([far.cpp](far.cpp), [far_stats.txt](far_stats.txt)):

| τ | 14 | 17 | 20 | 25 | 30 | 40 | 50 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Noise | 0.0054 | 0.0055 | 0.0044 | 0.0010 | 0.0006 | 0.0004 | 0.0002 |
| Noise / signal | 6.7 | 11 | 0.4 | 0.3 | 0.7 | 1.1 | 0.9 |

- **The noise sits where the source's light cone meets the receiver's.** That's a sphere at half the time between them. While it lies before the switch, noise stays put as the signal falls. Once it lies after the switch, noise drops and then keeps step with the signal, as Proposition B says.
- **More points don't help single points** (E1). At τ = 8 with the switch at 4.8, the noise is 0.0050, 0.0071, 0.0094 and 0.0103(12) at density 1, 4, 16 and 64. The estimate made before the runs was 0.013 in the limit.
- **A correction to earlier reports.** The referee and judge say that the noise outlasts the signal after a switch in two dimensions. That's because each longer run also moved the switch later. With the switch fixed at t = 5, mean square × τ is 0.87, 0.86, 0.85(3) and 0.79(10) at τ = 10, 20, 40 and 80 ([d2_fixed_switch.txt](d2_fixed_switch.txt)). So noise and signal fall together. NUMERICAL.

## The wall at rest

**In four dimensions even the average fails.** In two dimensions the average was exact and only the noise grew. Here the averaged rule at density 1 grows about e^(0.17 Mτ), read off between two similar points of its wobble at τ = 21 and 39. It still grows at mass × spacing 0.71 (about half that rate), and at 0.5 it turns up only after τ of about 45 ([wall_avg.py](wall_avg.py), [wall_q0.txt](wall_q0.txt)). NUMERICAL. The rates are read by eye off a wobbling curve.

## How the code was checked

| Check | Result |
| --- | --- |
| K_m's average error against Gravity 13 (0.009 and 0.09) | 0.0085 and 0.094 |
| Exact kernels put through the averaged solver | True wave to 1 part in 10,000 |
| Step-by-step solver against the pole of its transform | Agree to 5 figures at τ = 8 to 16 |
| Two dimensions, against the referee's 0.088, 0.091, 0.091 | 0.0873(8), 0.0931(15), 0.0864(26) |
| Webs against the averaged equation, frozen rule, τ = 12 | Constant 0.00135(1) against 0.00133. Switch −0.00048(2) against −0.00047. Drift −0.00041(1) against −0.00040. Wall 0.00177(2) against 0.00177 |
| Same, step by step, τ = 12 | Switch 0.081(1) against 0.083. Drift 0.171(2) against 0.173. Constant −0.0175(4) against −0.0164 |
| Constant mass: true wave from two separate programs | Agree within about 1% |

**Three slips caught on the way,** all fixed before the tables above: too few interpolation points at τ = 40, a one-sided sum at the switch, and too few modes at τ = 20. The first runs at τ = 12 also had step-by-step averages 7% to 17% low, by up to 4 standard errors. More webs brought them within 3, so we put it down to chance, but it's the least tidy check.

**Cutting off boosts misleads** (E5). In a tube of radius 2.5/M, step by step reaches only 0.03 at τ = 12, against 0.17 on the full web. In a tube of radius 4/M it reaches 0.27. So don't trust growth rates from tubes.

## Weakest steps

1. **Propositions A and B have had no referee.** They're short, and Theorem 15 gives the weaker "no exponential" by itself.
2. **"Later than step by step" is a comparison with a bad opponent.** Step by step in four dimensions goes wrong even on average, and even at constant mass.
3. **High density rests on few webs and one short time.** Only the average was followed to high density at long times.
4. **For the drift, only an upper bound with an unknown constant covers late times.** The runs stop at τ = 20, with 16 webs.
5. **One pair of masses, one blur, everything at rest.** A fast-moving detector sees the switch noise for longer.

## What this leaves open

- **How long does the frozen rule stay accurate, as a function of mass × spacing?** For real particles that number is tiny, and we have no formula for the time at which the error reaches the signal.
- **Is there a kernel for one mass, using order alone, whose average has no massless part?** It should help the drift and the wall. It would be a new rule and need its own tests.
- **A wall at rest still has no rule in four dimensions,** except perhaps by rebuilding coordinates.
