# Claims locked before opening the hidden half

Written 26 December 2026, 14:31 UTC, before any statistic was computed on the hidden half. Each claim is run once, by `scripts/07_locked.py`, with nothing retuned. A claim passes if p is below 0.05.

Masses are "chirp masses", the mass combination these detectors measure best, in Suns. We use the middle released value for each event (waveform IMRPhenomXPHM), for pairs where both objects are above 3 Suns and the false alarm rate is under one a year. Random seed 777.

"Smooth masses" means redrawing the masses of the same half with a blur of 0.3 of their spread in log mass, keeping the mean and spread, 20,000 times.

| Claim | Exact statistic | Open half |
| --- | --- | --- |
| **L1. Masses repeat at a fixed ratio.** Events cluster at 8.0 Suns and each step of 1.84 times above and below it. | Mean of cos(2 pi ln(M/8.0) / ln 1.84), higher than smooth masses give | 0.305 against 0.059, p = 0.00005 |
| **L2. The half-way points are empty.** Few events lie near 10.2, 19.4 and 37.0 Suns. | Number of events within 0.1 in ln M of any of the three, lower than smooth masses give | 25 against 44.3, p = 0.0001 |
| **L3. There are more than two peaks.** The rungs near 14 and 46 Suns stand out from their flanks. | Third rung: share of events from 9.8 to 21.5 that lie in 12.8 to 16.5, against 0.32 by width. Fourth: share from 33.5 to 60 that lie in 40 to 52, against 0.45. One-sided binomial tests, joined by Fisher's method | p = 0.101 and 0.136, together 0.073 |
| **L4. More events at weekends.** | Share of events from April 2019 on (O3 and O4) that fall on a Saturday or Sunday (UTC), higher than simulated detections in the same runs give | 0.399 against 0.326, p = 0.028 |

## What we expected, written at the same time

- L1 could pass for a dull reason. Two peaks alone, at 8 and 28 Suns, fit a ratio near 1.84, because 28/8 is close to 1.84 squared. L3 is the test that tells a ladder from two peaks.
- L1 and L2 look at the same feature from two sides. They don't count as two findings.
- L1 isn't new. Tiwari and Fairhurst reported it in 2020. L2 matters because Tiwari's 2026 paper (arXiv:2606.18081) predicts small extra peaks at 10.2, 19.4 and 37.0 Suns. We saw dips there.
- L4 is the weakest. We picked "weekends" after seeing the counts by day.

## Results on the hidden half

Run once on 26 December 2026, straight after locking. 158 black hole pairs, and 162 events for L4.

| Claim | Hidden half | p | Verdict |
| --- | --- | --- | --- |
| L1. Repeat at a fixed ratio | 0.184 against 0.036 | 0.0046 | **Passes** |
| L2. Half-way points are empty | 37 events against 45.9 | 0.068 | Fails |
| L3. More than two peaks | Third rung 7 of 25 (p = 0.745), fourth 10 of 33 (p = 0.971) | 0.96 | Fails |
| L4. More events at weekends | 0.346 against 0.327 | 0.34 | Fails |

L1's odds become 0.018 after allowing for four locked claims, and about 0.23 if you charge it for all 51 tests we tried.
