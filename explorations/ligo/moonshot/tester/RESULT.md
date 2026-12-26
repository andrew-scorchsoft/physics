# Stage 2: no return pulse in GW250114 at 8.5 to 14 ms

**Verdict under the locked rule: MODEL EXCLUDED. Nothing stands above the noise.** Status: NUMERICAL.

Run once on 26 December 2026, 14:50 UTC, by the tester, after [STAGE1.md](STAGE1.md) was written. No setting was changed afterwards.

## The registered search

`return_search.py --on-source`, unedited. Output in `../results/on_source.json`.

| | Value |
| --- | --- |
| Statistic | **3.90** (Hanford 3.33, Livingston 2.02) |
| Best delay and shape | 11.25 ms, shape 0 |
| Noise trials | top 1% is 4.53, highest is 5.19 |
| 95% upper limit on the return's strength | **8.6** |
| Needed for exclusion | below 45 (predicted about 55) |
| Script's verdict | "model excluded, nothing above noise" |

## The corrected search

Stage 1 found that the registered limit isn't safe for every shape, so a second search was fixed in advance. It asked for a statistic below 16.

| | Value |
| --- | --- |
| Statistic | **2.98** (Hanford 2.81, Livingston 0.99) |
| Ordinary mergers in noise | middle 3.45, highest 8.16 |
| 95% upper limit | **below 10 for all 10 shapes and 4 delays** |

The script prints a limit of 2.2. Don't quote that: it's a straight-line guess between 0 and 10, where no fakes were run. At 10, the lowest 5% point is 4.51, so "below 10" is safe.

**Both conditions are met.** On the borrowed scale (0.1 of the wave gives about 6), a strength of 10 is roughly 17% of the wave's height. The prediction was 91%, and never below 76%.

## Checks made after looking (not part of the registered result)

- The merger is where it should be: strength 51 in Hanford and 58 in Livingston, 77 together. A scan of masses gives 78.4. LIGO's paper ([2509.08099](https://arxiv.org/abs/2509.08099)) says 76. So the search was looking at the right data.
- 9% of noise trials reach 3.90. Hanford alone reaches its value in 7% of trials, Livingston in 34%. They prefer different delays (11.25 and 10.0 ms). There's nothing to explain.
- Starting the fit at 4, 5, 7 or 8 ms gives 3.7 to 4.2. The least ordinary of those four is beaten by 2.4% of noise trials.
- Fake returns added to the real merger data were found. At strength 45 the corrected search gave 29 or more in all 400 trials. The registered search dropped as low as 3.7 for gentle shapes, which confirms the stage 1 worry: **on its own, the registered search could have missed them.**

## What it means

- A clean return of the predicted size, 8.5 to 14 ms after the peak, isn't there.
- That rules out the version registered: equal steps of 8 pi Planck areas, responding in step, with an equally strong line at zero area change and no extra travel time.

## What it doesn't mean

- It doesn't rule out equal steps in general, or 8 pi in general. A scrambling horizon, or steps deep near the horizon (about 292 ms of extra travel), would show nothing here. The authors' [referee](../REFEREE.md) found that without the zero-area line about 0.7 of the wave returns *before* 9.9 ms. We didn't search there.
- It isn't a proper measurement of how much a horizon reflects. The return shapes are stand-ins, not solutions of the wave equation.
- The link from "91% returned" to "strength 55" comes from [2610.12429](https://arxiv.org/abs/2610.12429). If that overstates the inward wave by more than about 5 times, the exclusion goes.
- The result agrees with Einstein's gravity, which predicts nothing here. It adds no evidence for anything new.

## What would change our mind

A wave-equation return shape that the numerical-relativity fit can hide at strength 45, or an inward wave more than 5 times weaker than the published one.

Files: `on_source_fixed.json`, `posthoc.json`, `posthoc_snr.json`, `posthoc.py`, `posthoc_snr.py`. Strain was never saved in the repo. The first draft of `posthoc.py` gave Hanford a strength of 38, because the data weren't tapered. Tapering fixed it. It affected only that check.
