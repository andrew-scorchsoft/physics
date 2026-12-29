# What else would sink the frozen rule in four dimensions

Written on 28 December 2026, before any solve of the averaged equation and before any sprinkling. F1, F2 and F3 are frozen in [the folder's README](../README.md) and aren't changed here. Units: density 1, so the spacing ℓ is 1, unless stated. μ is a mass squared, m = √μ.

## Is the step-by-step rule's growth visible in runs we can afford?

Yes. In four dimensions the *average* of the step-by-step rule grows at fixed density, so its noise must too. The rate is the pole of L/(1 + μL), with L the transform of the averaged link kernel ([growth.py](growth.py), [growth.txt](growth.txt)). NUMERICAL.

| μℓ² | mℓ | growth rate of the average, per ℓ |
| --- | --- | --- |
| 0.25 | 0.50 | 0.076 |
| 0.5 | 0.71 | 0.17 |
| 1 | 1.00 | 0.33 |
| 2 | 1.41 | 0.55 |

A causal interval of length T holds πT⁴/24 points: 2,700 at T = 12, 21,000 at T = 20, 51,000 at T = 25. So with labels μℓ² = 1 and 2 the average alone grows about e⁵ by T = 12, and with 0.5 and 1 by T = 20. The runs will use those masses. A run that doesn't show the step-by-step growth counts as "too short", not as evidence for the frozen rule.

## Extra kill tests

| # | What would sink it, or our claim about it | How it's tested |
| --- | --- | --- |
| **E1. Noise at the light cones** | The link term is large next to a light cone, however dense the points. For a switch in time, one point near the sphere S where the two cones meet carries weight about (Δμ/ρ) × (link)². Its mean square is Δμ²/(192π³) at leading order (rms 0.013 Δμ), **with no ρ in it**. The signal between two single points is at most 0.064 μ/(mτ)^1.5. So between single points the noise should beat the signal after a few 1/m at every density, if S lies on the early side. Only blurring can help. If the blurred noise doesn't fall as ρ rises either, the rule is useless in four dimensions | Point source and point detector next to blurred ones, at several densities |
| **E2. A false massless part** | K_m's average is only roughly right, and nothing makes its error respect the mass. If the error's integral isn't zero, the average has a small massless part that doesn't oscillate and outlasts the true wave. With a changing mass it's fed back in at every step | Zero mode of the average at late times. Report its size against density |
| **E3. Error that shrinks at fixed time but grows with time** | F1 as frozen asks only about density. An error that shrinks with density but grows with time would pass F1 and still limit the use | Error against time as well as density |
| **E4. Runs too short** | Gravity 13's Table 2 has a run that looks quiet until τ = 200 | Runs alone can't show "no exponential". Use a written bound (Theorem 15's argument, or shorter) for all times, and say how far the runs go |
| **E5. Hidden frame** | A tube or box cuts off boosts and can hide growth | Sprinkle the whole causal interval, which has no cut-off. Then repeat in a tube to see how much a cut-off hides |
| **E6. Rare samples** | The mean square may rest on a few webs | Report median, rms and the share of the mean square in the top 5% of webs |
| **E7. Losing to doing nothing** | If the rule that ignores the change, or the one that puts one fixed mass in the kernel, does as well, the frozen rule buys nothing | Fixed-reference rule on the same webs |
| **E8. The wall** | Expected to fail. If it doesn't grow in the runs, that's a surprise to check, not a pass | Same runs, long enough for the count of crossings to matter |

## What a pass would and wouldn't mean

A pass on F1 to F3 covers these masses, times and blurs in flat space. It's one classical field on random webs. It wouldn't make the average exact: two proofs say that's impossible in four dimensions.

## Choices fixed now

- Labels: 1 and 2 in units of M². Density set by Mℓ = 1, 0.71, 0.5, 0.4 and, for the averaged equation, smaller.
- Switch at the middle of the longest run. Drift linear in time from 1 to 2 across the longest run. Wall at z = 0, with source and detector at rest on it.
- Source and detector: weight (1−(t/s)²)²(1−(r/R)²)² with R = 2/M and s = 1/M, normalised to 1 and applied only to sprinkled points. Fixed in units of 1/M, not ℓ.
- Signal: the size of the true wave with the same blurs, as the root mean square over one period times √2, so that zeros of the wave don't distort the ratio.
- Noise: root mean square of (rule − its own average), and the full error (rule − true wave).
