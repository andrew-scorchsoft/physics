# K03: how wide is the bundle of longest chains, and what shape is it?

27 December 2026. One AI agent wrote and ran this. A fresh AI referee [measured the same things with their own code first](REFEREE.md). The simulation held up. The shape claim was wrong and one side result turned out to be known. This page has the corrections. No specialist has checked it. **Nothing here meets the bar for a breakthrough:** it tests numbers KPZ theory already predicts. Status labels: NUMERICAL unless marked. [PRIOR-WORK.md](PRIOR-WORK.md) has the definitions and the KPZ numbers.

## What we found

1. **The width exponents in 2611.09056 are low in 3+1 because its intervals are short.** Our widths, fitted over the sizes in its figure, give back its exponent (0.114 against 0.115). In 2+1 there's drift of the same sign, but its error bar nearly reaches the KPZ value anyway. The local exponent rises with size in 3+1, to 0.58 ± 0.03 against an expected 0.59. In 2+1 it scatters about 0.60 to 0.62 from T = 32.
2. **The bundle isn't an exact ellipsoid.** An ellipsoid means width ∝ [s(1−s)]^p with p = 1/2. Plotted against time, as the source does, the ends are more pointed: p is 0.56 to 0.60 above 1+1 and falls slowly with size. An ellipsoid is excluded in all three cases at the sizes we ran.
3. **Our proposed shape, p = ξ, fails in 1+1 and is disfavoured above.**
4. **Much of the "thickness" isn't thickness.** It's one bundle wandering off the axis. In 3+1, at the source's sizes, the bundle's own spread is still 35% to 44% of the mean square.
5. **3+1 doesn't settle the length exponent.** The spread of L there is about one step, so rounding to whole numbers matters.

*FALSE, in the first version: that the ellipsoid fits "by accident" near T = 64, and that 3+1 is still open. We'd measured position along the chain by step number, not time.*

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

The 1+1 table leaves out two rows: 0.580(39) for 2048–4096 and 0.71(8) for 4096–8192. The first is low. The referee's new run at T = 4096 gives 0.667(19) from 512 to 4096, so that looks like chance.

All sizes and all six widths are in [results.txt](bundle/results.txt). The source's "all elements" version drifts much more than its middle-third version: 0.48, 0.50, 0.53, 0.55 in 3+1.

## How big is the drift?

Fit one straight power law to our own data over sizes up to N = 1.1 million (the source's D = 4 figure stops near 210,000), and compare with the right answer:

| | Middle third | Off by | All elements | Off by | Source, middle third |
|---|---|---|---|---|---|
| 1+1 | 0.650(2) | −0.017 | 0.635(1) | −0.032 | 0.70 |
| 2+1 | 0.591(2) | −0.029 | 0.561(2) | −0.059 | 0.57 |
| 3+1 | 0.533(3) | −0.057 | 0.488(2) | −0.10 | 0.56 |

- "Off by" is against exact 2/3 in 1+1, and against KPZ values elsewhere. The statistical error is tiny and the bias is roughly ten times larger, or more. That's the trap in quoting one fit.
- The source says its exponents "seem to match" KPZ, which is fair at its precision in 3+1.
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
- **3+1 is not settled.** Variance is 0.55 to 1.3. Taking off 1/12 for whole-number rounding moves the local β from 0.19–0.21 up to 0.22–0.23, and the last step is 0.01(7), over two standard errors low. [REPORT.md](REPORT.md) has the longer flat runs.
- Skewness and kurtosis for the 3+1 droplet are offered as rough numbers at short chains (19 to 173 steps), not as limits.
- Two skewness values looked odd: 0.04(7) in 2+1 at T = 256 and a high one in 1+1 at T = 512. The referee ran new seeds. The first is now 0.29(5) on 2,100 intervals (expected 0.33), and the second 0.231(33) on 4,000 new ones (expected 0.224). Both were chance.

## Shape

Best p in width ∝ [s(1−s)]^p. The answer depends on what s means. The source plots against **time**. Our first version used **step number**. They differ at finite size, because chains gain fewer steps per unit time near the tips.

| | T | p by step number | p by time |
|---|---|---|---|
| 1+1 | 64 / 256 / 1024 / 2048 | 0.52 / 0.58 / 0.60 / 0.61 | 0.68 / 0.64 / 0.63 / 0.62 |
| 2+1 | 32 / 64 / 128 / 256 | 0.44 / 0.50 / 0.53 / 0.56 | 0.63 / 0.60 / 0.59 / 0.60 |
| 3+1 | 32 / 64 / 128 | 0.43 / 0.47 / 0.52 | 0.57 / 0.56 / 0.56 |

The referee's new seeds, by time: 0.576(10) in 2+1 at T = 256, and 0.584(5) and 0.570(8) in 3+1 at T = 32 and 64. An exact ellipsoid fits those badly (χ² of 181, 694 and 256 on 14, against 5, 8 and 7 for the best p). Leaving out more of the tips weakens this at T = 64, to 0.536(22).

- The two versions close in on each other from either side, so they should meet at large T.
- To be fair to the source, it writes "much like an ellipsoid" about one scatter plot. It never claims p = 1/2.
- p = ξ fails both ways in 1+1 (0.62 to 0.64 against 0.667). Above that it's two to four and a half standard errors off, with drift of the same size.
- *Near a tip* the width grows as (distance from the tip)^q. In 1+1, q is 0.61 one to four steps out and 0.65 at 15 to 57. In 2+1 it's 0.58 rising to about 0.60. In 3+1 it's 0.55 to 0.56. All are above the ellipsoid's 1/2, and all sit below ξ. These use step number.
- **Why p = ξ fails (our argument, CONJECTURE).** [2609.39675](https://arxiv.org/abs/2609.39675) supports part of it: a path's steps near its start follow a different law from those inside. Scaling only fixes the power at the very tip. Near a tip, a chain meets a landscape that is rough but level on average. In the middle it's squeezed from both sides. So the constant in front differs, and the shape isn't one power from end to end. The correction near the tip should fade only as about s^(1/3) in 1+1, which is slow. A power of about 0.6 in 1+1 is a description, not a law.

## Wandering and inner spread

The root mean square inner spread in the middle third grows about as T^(1/2): 0.496(8) in 1+1 (T ≥ 64), 0.493(14) in 2+1 (T ≥ 64) and 0.473(10) in 3+1 (T ≥ 16). Its share of rms² falls from 0.19 to about 0.04 in 1+1, 0.30 to 0.14 in 2+1, and 0.44 to 0.27 in 3+1.

**That isn't the width of a typical bundle.** Rare sprinklings with two well-separated groups of longest chains carry much of it. In 1+1 at T = 512, 5% of them carry 74% of the variance. The mean spread grows more slowly, about as T^(1/3) in 1+1.

**The reason is KNOWN.** It's the droplet argument of Fisher and Huse (1991) and Hwa and Fisher, set out in [cond-mat/0602200](https://arxiv.org/abs/cond-mat/0602200). Two groups a distance T^ξ apart tie with chance about T^(−β). So the mean square grows as T^(2ξ−β), and 2ξ − β = 1 in KPZ. The mean grows as T^(ξ−β). We found no earlier measurement for longest chains.

For 2611.09056, its conclusion that the tube grows without limit stands. In 1+1 that's already a theorem ([math/9910146](https://arxiv.org/abs/math/9910146)). But much of what it measures is how far the bundle sits from the straight line, not how spread out it is.

## Side result: the length constant

Fitting L = vT + aT^β + c with β fixed at KPZ gives m = 2.255(1) in 2+1 (m is L/N^(1/D) for long chains) and about 2.32(1) in 3+1. The brackets cover the fit only, with a guess at the correction's form.

A footnote in 2401.17376 suggests the constant α (proper time per step) is the same, 1/√2, in 1+1, 2+1 and 3+1. **Our 2+1 numbers disagree, without any fit.** Joining two chains end to end shows that mean L/T can only rise towards its limit when T doubles. At T = 1024 it's already 1.4306(5), and equal constants need a limit of 1.4142. So α is at most 0.700 in 2+1 (two standard errors, statistical), below the 0.707 of 1+1. The referee's own 14 sprinklings at T = 512 give 1.4209(13), also above 1.4142. The same bound rules out m = 2 in 2+1, which [1807.08701](https://arxiv.org/abs/1807.08701) found its smaller runs "consistent with". Its main text also says α doesn't fall from 1+1 to 2+1, and it does. The published 2.296 and 2.278 for m already pointed this way. The footnote is only a suggestion ("seems to suggest"). In 3+1 the fit gives α about 0.716, but there's no such bound there.

## What would change our mind

- A local ξ in 3+1 that stops short of 0.59 at T = 256 or more. We dropped that size: 12 intervals would have told us nothing.
- A p by time that falls to 0.5 as T grows.
- An inner spread that clearly leaves T^(1/2) in any dimension.

## Files

In [bundle/](bundle/): `bundle.cpp` (its header has the build line and modes), `run.sh` (every size, cut and seed), `fit.py` (all tables), `results.txt`, `validate.txt`, `run-log.txt`, and `data/` with per-interval results for the slower sizes. The rest reruns in minutes from `run.sh`. Total: about two hours on one shared core.
