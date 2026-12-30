# Precision numbers: do the disagreements follow a pattern?

**No sign of new physics.** We ran 75 tests on about 11,300 particle measurements and 2,550 measured nuclear masses. Five patterns were strong enough to lock. Three passed on the hidden half, and all three say something about how people estimate errors, not about nature. We also found a factor-of-100 error in one 2026 particle data entry, subsequently confirmed by the Particle Data Group.

The broader analysis is AI work with no outside specialist review. PDG confirmed the specific data correction described below.

## The three patterns that held up

"Spread" means the typical size of a miss compared with its stated error. It should be 1.

| Pattern | Open half | Hidden half | Most likely reason |
| --- | --- | --- | --- |
| **Resonances from partial-wave analysis disagree far more than their errors allow.** These are short-lived particles picked out of overlapping signals by a model fit | 2.8 times the spread of other results | 2.3 times | Different models give different answers, and the quoted errors don't cover that. In the PDG files, almost none of these results lists a separate systematic error |
| **Guessed nuclear masses do better than promised.** The mass tables fill gaps with estimates. When someone later measured them, the misses were small | Spread 0.71 | Spread 0.61 | The table-makers are cautious on purpose |
| **Since 1990, new particle results have drifted further from the average of earlier ones** | Correlation +0.10 | +0.10 | Mostly bookkeeping: see below |

Each has a hidden-half p of 0.0005 or less. Multiplied by all 75 tests, that's about 0.04. [LOCKED.md](LOCKED.md) has the exact claims.

### Why we don't trust the drift much

- PDG leaves some results out of its averages. By our rough count it has left out about 36% of results from the 1970s and 1980s (not counting ones that were replaced), but only 12% from the 2020s. Old misfits have been weeded out and new ones haven't.
- Put those results back and the drift more than halves, to +0.04 (p = 0.05).
- Drop hidden-half papers that also appear in the open half and it falls to +0.06 (p = 0.10).
- It's small anyway. The spread goes from 0.99 in the 1990s to 1.23 in the 2020s.

### Is any of this already known?

- **Partial-wave results: yes, in general.** [Vrana, Dytman and Lee](https://arxiv.org/abs/nucl-th/9910012) already wrote that errors in the input data were "underrepresented". We've only put a size on it. Our 654 results come from just 18 papers, so this is about a few analyses, not hundreds of independent ones.
- **Guessed masses: partly.** The [AME2020 paper](https://www-nds.iaea.org/amdc/ame2020/AME2020-a.pdf) (section 5) says these errors come from "a guess on how much the estimated mass may change". A [2026 paper](https://arxiv.org/abs/2607.10894) calls them "deliberately generous". We didn't find anyone who had measured how generous. Our answer is about 1.5 times too wide. That doesn't make the search exhaustive.
- **Drift: not found.** [Bailey (2017)](https://arxiv.org/abs/1612.00778) found far more big misses than a bell curve allows, as we do. He also found that removing pre-2000 results mostly doesn't shrink them.

## A confirmed correction to the 2026 particle tables

In the initial 2026 release, a Belle II result for the decay B⁰ → K*(892)⁰γ was stored 100 times too large. PDG identifier: S042R16.

- [Belle II reports](https://arxiv.org/abs/2411.10127) (4.14 ± 0.10 ± 0.11) × 10⁻⁵. PDG's own footnote quotes the same number.
- The [PDG listing](https://pdg.lbl.gov/2026/listings/rpp2026-list-B-zero.pdf) prints 4140 × 10⁻⁶ next to neighbours of about 40 × 10⁻⁶.
- It went into the average. We can nearly reproduce PDG's 4.20 ± 0.25 with the wrong value. With the right one we get 4.16 ± 0.14, in units of 10⁻⁵.

**The likely cause is a missing "× 10⁻²".** PDG's footnote rescales the result from an assumed 48.61 to (48.6 ± 0.8) × 10⁻². The first number has no "× 10⁻²", so the result gets multiplied by 100: 4.14 × 10⁻⁵ × 48.61 / 0.486 = 0.00414, which is exactly what's stored. The matching entry for the charged decay has the "× 10⁻²" and is stored correctly. Checked on PDG's live site on 26 December 2026. It wasn't on their list of corrections.

So the central value barely moves, but the error is nearly twice as big as it should be, because the most precise result is almost ignored. We scanned the other averaged entries for the same kind of slip and found no more. Andrew wrote to the Particle Data Group on 26 December 2026 ([M01](../../../OUTBOX.md#m01)). Reproduce the original investigation using the original data snapshot and `scripts/09_pdg_entry_check.py`.

### 30 December 2026: confirmed by PDG

PDG confirmed through direct correspondence that the assumed neutral B-pair production fraction had lost its factor of 10⁻². The correct Belle II branching fraction is 4.14 × 10⁻⁵, not 4.14 × 10⁻³. PDG reported correcting the database entry and updating its average and fit. On 30 December the [original PDF, page 134](https://pdg.lbl.gov/2026/listings/rpp2026-list-B-zero.pdf#page=134) still contained the earlier value and average; the [Belle II paper](https://arxiv.org/abs/2411.10127v3) gives the correct measurement. The public [pdgLive entry](https://pdglive.lbl.gov/DataBlock.action?node=S042R16) also still showed the original average 42.0 ± 2.5 and fit 42.1 ± 2.4 (units of 10⁻⁶). At 20:37 UTC, the [REST summary](https://pdgapi.lbl.gov/summaries/S042R16) still returned the 2026 fit (4.21 ± 0.24) × 10⁻⁵, scale factor 2.027444, consistent with the old fit. The corrected database values had therefore not propagated to these public outputs at the time of checking. The 4.16 ± 0.14 estimate above remains our own calculation, not an official updated value.

This is a narrow but concrete contribution to the reliability of a widely used particle-physics reference. The wrong entry and inflated errors could affect downstream use of that measurement or the uncertainty of its average. We have not established that any particular published analysis was affected. This was a data audit, not a discovery of new physics. Credit Belle II for measuring the decay and PDG for maintaining and correcting the compilation.

## What failed or was explained away

- **BaBar and Belle above LHCb:** looked good on the open half (p = 0.001), failed on the hidden half (p = 0.26).
- **Recent nuclear mass measurements moving too much:** open 1.40, hidden 1.06 (p = 0.27). Failed.
- **Imprecise decay rates come out bigger:** strong (p = 0.001), but honest results show it too when error bars grow with the measured value. Our simulation gives up to 0.21 ± 0.03, and the data give 0.25.
- **Isomer energies cluster at shared values:** rounded numbers.
- **BES2 decay rates above older DM2 and Mark III ones:** p = 0.002 before correction. Too few such pairs are in the hidden half, so it's untested.

## Clean nulls, and what we would have seen

| Question | Result | We'd have caught |
| --- | --- | --- |
| Do values drift up or down with publication year? | No (p = 0.64) | A drift of 0.06 sigma per step in rank, 80% of the time |
| Do nuclear masses follow a four-nucleon rhythm beyond the smooth trend? | No (p = 0.46) | About 22 keV, 80% of the time |
| Do matter-antimatter asymmetries lean one way? | 44% of 144 are positive (p = 0.21) | Roughly a 62 to 38 split |
| Is there an 11-year solar rhythm in particle results? | No (p = 0.14) | Not measured |
| Do results pile up just above 3 sigma? | No (p = 0.63) | Not measured |
| Are mass misfits linked to half-life, spin, discovery year or isomers? | No (all p above 0.4) | Not measured |

The controls behaved. The lead author's first initial did nothing (p = 0.15), and neither did prime atomic numbers (p = 0.38).

## How we did it

1. **Checked we could read the data.** Our Higgs mass average is 125.131 ± 0.112 GeV, the same as PDG's. Our neutron lifetime is 878.32 ± 0.43 seconds against PDG's 878.35 ± 0.44.
2. **Split it.** Particles were paired by number of measurements and a coin sent one of each pair to each half (seed 20261226, [split-pdg.json](split-pdg.json)). The nuclear chart was cut into 6 × 6 blocks and split the same way.
3. **Tested the method.** On scrambled data, the five locked tests gave false alarms 3% to 6% of the time. They found planted signals of about the observed size 85% to 100% of the time.

## Cautions

- The task suggested 15 to 40 tests. We ran 75, and [TESTS.csv](TESTS.csv) lists them all. We also looked at breakdowns by decade, experiment and size of error on the open half to choose what to lock.
- The halves aren't fully independent. The same papers and the same table-makers feed both.
- After the first open-half run we added one cleaning rule. It drops entries that hold two answers under one heading, such as the neutrino mass splitting for both orderings. The split was already fixed.
- Some p-values treat linked results as independent, so they look stronger than they are. The locked claims don't, except C5, which failed anyway.
- We couldn't use HEPData, which blocked automated requests. We didn't test the CODATA constants. See [SOURCES.md](SOURCES.md).

## Where to look next

If cautious guessing explains the nuclear result, the next mass table should show it too: estimates in AME2020 that have since been measured should miss with a spread of about 0.6 to 0.85, not 1. That's a clean prediction someone else could test.

## Run it

Put the files from [SOURCES.md](SOURCES.md) in one folder, set `PN_DATA` to it, then run the numbered scripts in `scripts/`. They need Python with NumPy and SciPy. `06_planted.py` takes about three minutes and the rest take under a minute.
