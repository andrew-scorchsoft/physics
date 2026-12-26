# Gravitational waves: looking for the unexplained

**In short:** nothing new. We ran 51 tests on 492 detected collisions and locked four claims. One passed on data we'd kept hidden: black hole masses bunch up in a pattern that repeats at a ratio of about 1.84. Others reported that in 2020, and two ordinary peaks explain most of it. It isn't a discovery.

## What we looked at

When two black holes or neutron stars collide, they send ripples through space. LIGO, Virgo and KAGRA had recorded 492 likely collisions by the end of their fourth run in November 2025. The last batch came out this month, so few people have searched it.

We used 336 of them: those with a false alarm rate under one a year, plus every event from the first two runs (326 are pairs of black holes with full measurements). We split the list at random into an open half and a hidden half.

**Were we reading it correctly?** Yes. We count 67 strong candidates in the newest batch, as the release says. For 130 events, our middle values for mass match the published ones to within 0.04 of the measurement error, as expected from sampling.

**What detectors can see.** They hear heavy, near, face-on collisions best. So we compared events with 285,000 simulated signals that the collaboration hid in real detector noise and its searches found.

## The one that passed

**Claim L1 (KNOWN, repeated here).** Take the "chirp mass", the mass these detectors measure best. Events bunch around 8 and 28 times the Sun's mass, with gaps between. A ratio of 1.84 per step fits, as 28 divided by 8 is close to 1.84 squared.

| | Seen | Smooth masses would give | p |
| --- | --- | --- | --- |
| Open half | 0.305 | 0.059 ± 0.054 | 0.00005 |
| Hidden half | 0.184 | 0.036 ± 0.057 | 0.0046 |

A score of 1 means every event sits on a rung, and 0 means no pattern. The hidden odds are 1 in 54 after allowing for four locked claims. Charge it for all 51 tests and they are about 1 in 4.

**Is it a ladder, or just two peaks?** We locked a test for that too (L3), and the ladder failed. The rungs near 14 and 46 Suns didn't stand out in the hidden half (p = 0.96). When we fit two peaks plus a broad spread to the hidden half, they give a score of 0.138 ± 0.056. We saw 0.184, so the ladder isn't needed.

**In fairness**, L3 is a weak test. With 25 hidden events near the third rung, it would only catch a strong peak, holding about 60% or more of them. A small third peak could still be there.

**What others say.** Tiwari and Fairhurst reported peaks at 8, 14, 26 and 45 Suns in [2020](https://arxiv.org/abs/2011.04502), spaced by "a factor of around two". Their idea is that black holes merge, and the products merge again. Tiwari's [2026 paper](https://arxiv.org/abs/2606.18081) adds a weak peak near 19. Section 2 of that paper says he "did not perform a statistical analysis" to set the ladder's starting mass. We saw no bump near 19 in the raw counts, but we didn't correct those counts for what detectors miss, and the paper did. Farah and others checked an earlier catalogue in [2023](https://arxiv.org/abs/2301.00834). They found the peak near 35 Suns (the heavier black hole's mass) unlikely to be chance.

**What would change our mind:** a third peak near 14 Suns that passes the same locked test on the next catalogue.

**Where else to look.** If repeated mergers build the peaks, black holes in the second and later rungs should spin fast, at about 0.7 of the maximum. Tiwari's paper says most don't show this. Quiet black holes with ordinary star companions, which the Gaia satellite is finding, should show the first peak but not the later ones.

## Three that failed on the hidden half

| Claim | Open half p | Hidden half p |
| --- | --- | --- |
| L2. Few events half way between rungs | 0.0001 | 0.068 |
| L3. Peaks beyond the first two | 0.073 | 0.96 |
| L4. More detections at weekends | 0.028 | 0.34 |

L2 shares most of its evidence with L1, so it was never a separate finding.

## What we didn't find

These came out as chance would have them. The full list is in [TESTS.csv](TESTS.csv).

- **Direction.** No busier side of the sky, no link to our Galaxy's plane, the Solar System's plane or our motion through space. No clumping.
- **Turning sense.** Orbits turn clockwise as often as anticlockwise. No preferred direction for spin axes along our line of sight.
- **Time.** No link to the hour, the Moon, the season or the star clock. No bursts.
- **Instruments.** The two LIGO sites agree with each other and with the predicted signals. Events don't pull the calibration off its measured value.
- **Links.** Nothing clear between spin and distance, mass ratio or viewing angle.

**How big an effect would we have seen?** We planted fakes in made-up catalogues of the same size as the open half.

| Planted | How often we caught it |
| --- | --- |
| Events twice as likely in one half of the day | 100% |
| 65% of orbits turning one way | 95% |
| One side of the sky about 60% busier than the other | 90% |
| Northern events 1.5 times as likely as southern | 65% |
| Spin rising by 0.05 with each doubling of distance | 100% |
| A third of masses stacked at a repeating ratio of 1.9 | 100% |

The spin and mass plants were added without measurement error, so real effects would be somewhat harder to catch. On scrambled data, 4.5% of tests gave p below 0.05 and 1.1% gave p below 0.01, as they should. This check covered 29 of the 40 main tests. The other eleven need details the simulations don't carry, so they rest on random sign flips, rotations or event scatter alone.

## Mistakes we caught

Five tests looked exciting at first, and we'd made each one ourselves.

- **Spin axes all pointing one way (p = 0.0005).** We'd used an angle that is only known up to a half turn. Fixed: p = 0.18.
- **Virgo seeing too much signal (p < 0.0001).** Noise always makes a measured size larger. Fixed: p = 0.70.
- **Calibration 13 sigma off (p = 0.0005).** We'd assumed it starts at zero. It starts at a measured value. Fixed: p = 0.28.
- **Too few quick bursts (p = 0.002).** Our sample of simulated signals had clumpy dates. Fixed: p = 0.45.
- **Spin linked to distance (p = 0.001).** Signals with helpful spins are louder, so they're seen further off, and errors in the two go together. Fixed: p = 0.09.

All first-pass values are in TESTS.csv. We also cut nine near-duplicate tests before looking at any result.

## Limits

- The random split mixes all runs, so a fault affecting every run would pass the hidden half.
- We used one waveform model, IMRPhenomXPHM, for every event. The catalogue's own headline masses give the same answer for L1.
- Site-against-site tests use only the 73 to 76 open events with that detail in the release.

## Files

- [LOCKED.md](LOCKED.md): the exact claims, written before opening the hidden half, and what happened.
- [TESTS.csv](TESTS.csv), [PLANTED.csv](PLANTED.csv), [SPLIT.csv](SPLIT.csv), [ATTACK.txt](ATTACK.txt): results.
- [SOURCES.md](SOURCES.md): where the data came from.
- `scripts/`: run in number order with `python -I`. You'll need numpy, scipy and h5py, the catalogue saved as `gwtc.json`, and each Zenodo record's file list saved as `z<record number>.json`. The extra rows X1 to X7 in TESTS.csv use `ladder.py`.
