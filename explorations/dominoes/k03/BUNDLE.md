# K03: how wide is the bundle of longest chains, and what shape is it?

27 December 2026. One AI agent wrote and ran this. Nobody has refereed it, and no specialist has checked it. **Nothing here meets the bar for a breakthrough:** it tests numbers KPZ theory already predicts. Status labels: NUMERICAL unless marked. [PRIOR-WORK.md](PRIOR-WORK.md) has the definitions and the KPZ numbers.

## What we found

1. **The width exponents in 2611.09056 are low above 1+1 because its intervals are too short.** The local exponent climbs steadily with size, towards the KPZ value. In 2+1 it gets there. In 3+1 it has reached 0.58 ± 0.03, against an expected 0.59.
2. **The bundle isn't an ellipsoid, except by accident at the source's sizes.** An ellipsoid means width ∝ [s(1−s)]^p with p = 1/2, where s runs from 0 to 1 along the chain. The measured p climbs with size. It passes 1/2 near T = 64 in 2+1 and between 64 and 128 in 3+1.
3. **Our proposed shape, p = ξ, is wrong too, at every size with a useful error bar.** Even in 1+1 with two million points, p is 0.61, not 0.667.
4. **Most of the "thickness" isn't thickness.** It's one thin bundle wandering off the axis. The bundle's own spread grows more slowly, about as T^(1/2) in every dimension, so relative to the wandering it shrinks.
5. **3+1 doesn't settle the length exponent.** The spread of L there is about one step, so rounding to whole numbers matters.

## Method

- Points at density 1 between two events a time T apart. f is the longest chain from the bottom up to a point, L is the largest f. The bundle is every point with f + b − 1 = L, b being the same count from the top.
- *Search:* points in time order, unit cells, running maxima for pruning. The search is exact.
- *Trimming:* a chain through a point far from the axis is shorter by a known average amount. We drop points where that loss exceeds a cut. It reaches 280 million points' worth of interval with 16 million real points.
- *Two widths.* The source's ⟨δ⟩: mean radius of bundle points, over all of them or the middle third by time. Ours: root mean square radius, averaging first over the points at each step of the chain, then over steps. Ours also splits into wandering (where the bundle's centre is) and inner spread (about that centre).
- *Errors* come from leaving out blocks of seeds, up to 40 blocks a size.

**Checks** ([validate.txt](bundle/validate.txt))
- Against all-pairs brute force: 307,672 points in 1+1, 2+1 and 3+1, no f, b or bundle point wrong.
- Against patience sorting in 1+1, a different algorithm, up to 6.9 million points: no difference.
- The cut against the whole interval, same points: 1,700 intervals, no difference. In the real runs the largest losses thin out by a factor of about four for each tenth of the cut, so we expect about one affected interval in 10,000 or fewer.
- In 1+1 the mean L sits a steady 0.5 above the exact two-term formula up to T = 512, and var L/N^(1/3) is 0.79 to 0.83 against the exact limit 0.813.

**A flaw we found.** Coordinates are rounded to a grid, which gets coarser as T grows. That makes the longest 1+1 chains slightly too long: 1.5 steps at T = 2048, 4 at 4096, 15 of 11,569 at 8192. It acts like a 0.1% change of scale, so it can't matter for widths or variances, but don't use those three mean lengths. By the same scaling it's at most 0.3 steps in 2+1 and far less in 3+1.

## Local exponents (between one size and double it)

Width exponent ξ. "Source" is ⟨δ⟩ over the middle third, "rms" is ours over the middle third.

| | N at the larger size | Source | rms | Length exponent β |
|---|---|---|---|---|
| **1+1**, exact 0.667 and 0.333 | | | | |
| T 16–32 | 512 | 0.644(8) | 0.663(8) | 0.367(10) |
| 64–128 | 8,200 | 0.653(9) | 0.661(8) | 0.327(10) |
| 256–512 | 131,000 | 0.680(12) | 0.683(11) | 0.364(16) |
| 1024–2048 | 2.1 million | 0.642(30) | 0.648(28) | 0.302(33) |
| **2+1**, KPZ 0.620 and 0.241 | | | | |
| 16–32 | 8,600 | 0.582(5) | 0.597(5) | 0.257(11) |
| 32–64 | 69,000 | 0.604(7) | 0.612(7) | 0.235(14) |
| 64–128 | 549,000 | 0.591(11) | 0.598(10) | 0.212(20) |
| 128–256 | 4.4 million | 0.646(20) | 0.636(17) | 0.240(35) |
| 256–512 | 35 million | 0.604(49) | 0.615(47) | 0.285(73) |
| 512–1024 | 280 million | 0.50(11) | 0.52(10) | 0.25(16) |
| **3+1**, KPZ 0.59 and 0.185 | | | | |
| 8–16 | 8,600 | 0.525(4) | 0.540(4) | 0.188(14) |
| 16–32 | 137,000 | 0.548(7) | 0.558(6) | 0.209(20) |
| 32–64 | 2.2 million | 0.562(18) | 0.570(17) | 0.205(36) |
| 64–128 | 35 million | 0.577(30) | 0.582(30) | 0.007(74) |

All sizes and all six widths are in [results.txt](bundle/results.txt). The source's "all elements" version drifts much more than its middle-third version: 0.48, 0.50, 0.53, 0.55 in 3+1.

## How big is the drift?

Fit one straight power law to our own data over the source's sizes only (N below 1.1 million), and compare with the right answer:

| | Middle third | Off by | All elements | Off by | Source, middle third |
|---|---|---|---|---|---|
| 1+1 | 0.650(2) | −0.017 | 0.635(1) | −0.032 | 0.70 |
| 2+1 | 0.591(2) | −0.029 | 0.561(2) | −0.059 | 0.57 |
| 3+1 | 0.533(3) | −0.057 | 0.488(2) | −0.10 | 0.56 |

- "Off by" is against exact 2/3 in 1+1, and against KPZ values elsewhere. The statistical error is tiny and the bias is roughly ten times larger, or more. That's the trap in quoting one fit.
- Our widths agree with the source's fitted curves to a few per cent, for instance 0.0863 T against 0.0863 T in 3+1 at N = 137,000. So its data look right.
- **Its 1+1 exponent, 0.70, is not explained by drift**, which pulls the other way. We don't know why it's high. The source used about 100 sprinklings a size.

**Allowing for the drift.** We add a constant: ⟨δ⟩ = A T^ξ + C, and rms² = A T^(2ξ) + C. That form is a guess, not derived. Fits use T ≥ 16 (T ≥ 8 in 3+1).

| | Source, middle third | rms, middle third | Expected |
|---|---|---|---|
| 1+1 | 0.661(4) | 0.660(2) | 0.667 exact |
| 2+1 | 0.626(10) | 0.614(6) | 0.620 |
| 3+1 | 0.598(14) | 0.578(9) | 0.588 to 0.593 |

In 1+1, where we know the answer, this lands about 0.007 low, three standard errors for the rms. Dropping more small sizes makes it wander further, down to 0.61(2) for T ≥ 256. So trust these to about 0.01 in 1+1 and 2+1, and about 0.02 in 3+1, whatever the brackets say. **Consistent with KPZ, not a precise measurement of ξ.**

## Spread of L between two fixed events

| | β, single power | β, power plus constant | Skewness | Kurtosis | KPZ droplet values |
|---|---|---|---|---|---|
| 1+1 | 0.337(2) | 0.341(6) | 0.227(12) | 0.08(4) | 0.224, 0.093 |
| 2+1 | 0.230(7) | 0.244(41) | 0.326(23) | 0.17(7) | 0.329, 0.211 |
| 3+1 | 0.185(12), poor fit | not determined | 0.35(4) | 0.15(11) | none found |

Fits use T ≥ 32 (16 in 3+1). Shape numbers pool the same sizes, each standardised first.

- 1+1 and 2+1 match the droplet, not the flat start (0.42 in 2+1).
- **3+1 is not settled.** Variance is 0.55 to 1.3. Taking off 1/12 for whole-number rounding moves the local β from 0.19–0.21 up to 0.22–0.23, and the last step is 0.01(7), over two standard errors low. 0.185 comes out of the fit, but so could a range of values. The long flat runs are the better route.
- Skewness and kurtosis for the 3+1 droplet are offered as rough numbers at short chains (19 to 173 steps), not as limits.
- **One odd point:** 2+1 at T = 256 has skewness 0.04(7), about four of its own standard errors low, and 1+1 at T = 512 is three high. We looked at dozens of numbers and found no fault, but someone should rerun those two sizes with new seeds.

## Shape

Best p in width ∝ [s(1−s)]^p, by rms per step, leaving out the outer 3% at each end. χ² is on 14, but neighbouring bins are linked, so use it to compare shapes only.

| | T | N | p | χ² best | χ² ellipsoid, p = 1/2 | χ² p = ξ |
|---|---|---|---|---|---|---|
| 1+1 | 64 | 2,000 | 0.525(2) | 157 | 406 | 6461 |
| | 256 | 33,000 | 0.579(3) | 3 | 1722 | 1759 |
| | 1024 | 524,000 | 0.604(8) | 1 | 494 | 155 |
| | 2048 | 2.1 million | 0.609(9) | 2 | 329 | 74 |
| 2+1 | 32 | 8,600 | 0.440(2) | 556 | 3108 | 20404 |
| | 64 | 69,000 | 0.499(3) | 96 | 97 | 5164 |
| | 128 | 549,000 | 0.526(4) | 14 | 106 | 1076 |
| | 256 | 4.4 million | 0.562(10) | 8 | 199 | 158 |
| | 512 | 35 million | 0.566(18) | 7 | 52 | 35 |
| 3+1 | 32 | 137,000 | 0.431(3) | 220 | 1482 | 6247 |
| | 64 | 2.2 million | 0.466(6) | 24 | 80 | 680 |
| | 128 | 35 million | 0.523(13) | 2 | 12 | 85 |

- In 2+1 the ellipsoid is ruled out from T = 128 up to 512. In 3+1 it's 1.8 standard errors away at our largest size, so **3+1 is still open**.
- *Near a tip* the width grows as (distance from the tip)^q. In 1+1, q is 0.61 one to four steps out and 0.65 at 15 to 57. In 2+1 it's 0.58 rising to about 0.60. In 3+1 it's 0.55 to 0.56. All are above the ellipsoid's 1/2, and all sit below ξ.
- **Why p = ξ fails (our argument, CONJECTURE).** Scaling only fixes the power at the very tip. Near a tip, a chain meets a landscape that is rough but level on average. In the middle it's squeezed from both sides. So the constant in front differs, and the shape isn't one power from end to end. The correction near the tip should fade only as about s^(1/3) in 1+1, which is slow. A power of about 0.6 in 1+1 is a description, not a law.

## Wandering and inner spread

Inner spread in the middle third, single power fits: 0.496(8) in 1+1 (T ≥ 64), 0.493(14) in 2+1 (T ≥ 64), 0.473(10) in 3+1 (T ≥ 16, last step 0.49(7)). Its share of rms² falls from 0.19 to about 0.04 in 1+1, 0.30 to 0.14 in 2+1, and 0.44 to 0.27 in 3+1.

**A reason for 1/2 (CONJECTURE, argued only).** Two groups of longest chains a distance T^ξ apart must tie exactly, and the chance of that falls as T^(−β). The mean squared inner spread then grows as T^(2ξ−β). KPZ has β = 2ξ − 1 in every dimension, so this is T^1, a spread of T^(1/2). We haven't searched for whether this is known. Do that before calling it a find.

For 2611.09056 this matters. Its conclusion that the tube grows without limit stands. But most of what it measures is one bundle's distance from the straight line, not how spread out the bundle is.

## Side result: the length constant

Fitting L = vT + aT^β + c with β fixed at KPZ gives m = 2.255(1) in 2+1 (m is L/N^(1/D) for long chains) and about 2.32(1) in 3+1. The brackets cover the fit only, with a guess at the correction's form.

A footnote in 2401.17376 suggests the constant α (proper time per step) is the same, 1/√2, in 1+1, 2+1 and 3+1. **Our 2+1 numbers disagree, without any fit.** Joining two chains end to end shows that mean L/T can only rise towards its limit when T doubles. At T = 1024 it's already 1.4306(5), and equal constants need a limit of 1.4142. So α is at most 0.699 in 2+1, below the 0.707 of 1+1. Its main text also says α doesn't fall from 1+1 to 2+1, and it does. The published 2.296 and 2.278 for m already implied this. In 3+1 the fit gives α about 0.716, but there's no such bound there.

## What would change our mind

- A local ξ in 3+1 that stops short of 0.59 at T = 256 or more. We dropped that size: 12 intervals would have told us nothing.
- A p in 3+1 that stays at 0.5 as T grows.
- An inner spread that clearly leaves T^(1/2) in any dimension.

## Files

In [bundle/](bundle/): `bundle.cpp` (its header has the build line and modes), `run.sh` (every size, cut and seed), `fit.py` (all tables), `results.txt`, `validate.txt`, `run-log.txt`, and `data/` with per-interval results for the slower sizes. The rest reruns in minutes from `run.sh`. Total: about two hours on one shared core.
