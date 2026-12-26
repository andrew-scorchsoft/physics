# What we expect to see in GW250114, written before looking

Written 26 December 2026, 14:18 UTC, before this agent opened any detector data (14:19). **Status: a prediction, not a result.** The merger itself is for a different agent to check.

## The model being tested

"A coherent ladder": horizon area comes in equal steps of `alpha` Planck areas, nothing comes back early, and the horizon responds in step with the wave. [PROOF.md](PROOF.md) shows the consequence. Everything that fell in returns once, after `T = 16 pi^2/(alpha kappa)`.

We test `alpha = 8 pi`, the one popular value the published search missed. Its search started at 12 ms.

| | Predicted |
| --- | --- |
| Delay after the direct signal | 9.89 ms, give or take 0.3 ms for errors in mass and spin. The burst itself takes up to 3 ms to peak, so we search for its peak 8.5 to 14 ms after the merger's peak |
| Share of the amplitude returned | 0.91 with the published line width, never below 0.76 with that width raised by half and doubled |
| Strength in the detectors | Signal-to-noise about 55, never below 45, using the scale in arXiv:2610.12429 (0.1 returned gives about 6) |
| Shape | A burst about 1 ms long, then ringing near 250 Hz, with little power below 184 Hz |

If Einstein's gravity is right, there is nothing at this delay.

## How it is decided

- **Statistic:** the extra signal-to-noise from adding the return to a fit of ordinary ringdown modes, in both detectors, taking the best of 4 shapes and all delays in the window.
- **Model excluded:** the 95% upper limit on the return's signal-to-noise is below 45.
- **Return claimed:** the statistic beats every noise trial, both detectors see it at the same delay, and its strength is above 45. Anything weaker is an oddity to log, not support for this model.
- **Neither:** anything else.

We expect the first outcome.

## What this can't settle

A null result says nothing about a horizon with the same steps whose hidden states scramble the wave. See the README.

## Added 26 December 2026, 14:25 UTC: calibration, still without the merger

We tuned the search on noise and fake signals only. Nothing within 8 seconds of the merger was downloaded, and the script refuses to do so unless told to run for real.

| Fake return, signal-to-noise | Trials | Statistic: lowest 1% | Middle | Top 1% |
| --- | --- | --- | --- | --- |
| None | 2,000 | 2.1 | 3.1 | 4.5 (highest 5.2) |
| 10 | 200 | 3.5 | 7.2 | 11.2 |
| 20 | 200 | 7.9 | 13.7 | 21.1 |
| 45 | 200 | 16.8 | 28.5 | 45.7 |

- A return of the predicted strength would stand far above the noise. A silent result should give an upper limit near 6 to 10.
- We fit two ringdown modes, not four. Four hid too much of the fake returns.
- The return shapes are stand-ins, not solutions of the wave equation. A fresh agent should swap in a proper template before calling this a measurement.
- The fake mergers have only the main mode. Real extra modes could leave a small excess, so an excess needs a referee before anyone interprets it.

**The command, for one run by an agent that didn't write it:**

`python3 explorations/ligo/moonshot/scripts/return_search.py --on-source`

## Added 26 December 2026, 14:36 UTC: a referee's caveat, still before the merger was looked at

The prediction, the search and the decision rule above are unchanged. A [referee](REFEREE.md) found that they rest on two assumptions we hadn't stated:

- **A line at zero area change, as strong as the others.** The usual kind of coupling gives that line no strength. Without it, about 0.7 of the wave's height returns before 9.9 ms and about 0.7 after, so the return isn't one clean pulse.
- **No extra travel time.** If the steps sit a Planck length outside the horizon, light needs about 292 ms more for the round trip, and nothing would arrive at 9.9 ms.

So a silent result at 9.9 ms rules out only the version that meets both.
