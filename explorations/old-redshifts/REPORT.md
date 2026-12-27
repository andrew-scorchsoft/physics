# Step 1: Sloan release 7 has the star-age fault too, and it's worse

27 December 2026. One agent, no referee. Status: NUMERICAL. It's about a software fault, not new physics, and it doesn't meet our bar for a step forward.

## Verdict

**Release 7 is not clean. Its redshifts drift with star age by 1.08 ± 0.03 times as much as release 18's when checked against MaNGA, and 1.27 ± 0.03 times against DESI.** The rule, fixed before looking, called it clean only below 0.5. So the claim about the [2011 cluster paper](https://arxiv.org/abs/1109.6571) goes on to a frozen test.

- **The pattern is different.** Release 18 is about right for young galaxies and low for old ones. Release 7 is low for old galaxies and *high* for the rest, by up to about 20 km/s for in-between ages.
- **We can see most of the cause.** Release 7 picked the best of several model galaxy spectra. On the same spectrum, those models disagree by about 20 km/s.
- **The 2011 result would probably grow, not vanish.** A rough forecast turns its -7.7 ± 3.0 km/s into about -13 to -15. That's a forecast, not a measurement.

## The frozen rule, as written

The offset is (neutral redshift minus Sloan)/(1+z), in km/s. A plus sign means Sloan reads low. Galaxies are main-sample ones, redshift 0.02 to 0.2, with the same spectrum in both releases: 618,784 on 1,782 plates. They're split into fifths by D4000, which rises with star age.

| Against | Release | Youngest | 2nd | 3rd | 4th | Oldest | Oldest minus youngest |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MaNGA (6,688) | 7 | -6.6 ± 0.4 | -10.0 ± 0.6 | -7.5 ± 0.4 | +1.2 ± 0.4 | +9.3 ± 0.4 | **+15.9 ± 0.6** |
| | 18 | -0.4 ± 0.4 | 0.0 ± 0.4 | +3.4 ± 0.3 | +8.3 ± 0.3 | +14.3 ± 0.3 | **+14.7 ± 0.5** |
| DESI (11,832) | 7 | -8.2 ± 0.5 | -19.6 ± 0.6 | -10.6 ± 0.8 | +2.2 ± 0.5 | +4.9 ± 0.5 | **+13.1 ± 0.5** |
| | 18 | -0.3 ± 0.3 | -1.7 ± 0.4 | +2.5 ± 0.5 | +8.7 ± 0.4 | +10.1 ± 0.4 | **+10.4 ± 0.5** |

Medians give the same answer (1.08 and 1.24). Errors come from resampling whole Sloan plates (MaNGA) or sky patches (DESI). MaNGA and DESI disagree on the second fifth because MaNGA's galaxies are nearer, and this fault grows with distance there (see below).

**A weakness in the rule.** It compares only the two ends, so it misses the hump in the middle. From the second fifth to the oldest, release 7 changes by about 19 km/s (MaNGA) or 25 (DESI).

## Checks

**We get our published release 18 values back.** With the earlier cuts: +15.1 ± 0.4 against MaNGA (published 15.1 ± 0.4) and +11.4 ± 0.6 against DESI (published 11.1 ± 0.7; the small change is probably from requiring a release 7 match). Release 7 gives +17.2 ± 0.6 and +16.5 ± 0.9 with the same cuts.

**Other ways of splitting agree.**

| Top fifth minus bottom fifth | Ratio, MaNGA | Ratio, DESI |
| --- | ---: | ---: |
| Fifths drawn within the matched sample | 1.11 ± 0.03 | 1.28 ± 0.03 |
| Only release 7's most trusted redshifts | 1.09 ± 0.03 | 1.48 ± 0.05 |
| Colour, ranked at fixed redshift | 1.23 ± 0.04 | 1.47 ± 0.05 |
| Star speed | 1.15 ± 0.03 | 2.03 ± 0.20 |
| Star speed, old galaxies only | 1.24 ± 0.05 | no use: neither release shows a trend |

**Glowing gas gives the same shape for release 7.** MaNGA's hydrogen-line redshift minus release 7 runs -4.5, -8.2, -1.2, +6.2, +10.6 km/s from young to old (errors 0.4 to 1.3). For release 18 it's +2.1 to +18.1. Few old galaxies have gas, so this is a weaker check.

## What release 7 minus release 18 does

This needs no third survey, so the errors are tiny. Release 7 is higher by 8.8 km/s on average. A constant shift like that would cancel in cluster work. The changes with galaxy type don't.

| D4000 | Redshift 0.02-0.05 | 0.05-0.1 | 0.1-0.15 | 0.15-0.2 | 0.2-0.25 | 0.25-0.3 | 0.3-0.45 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.0 to 1.4 | 7.6 | 8.6 | 9.7 | 8.3 | 6.3 | 4.8 | 5.7 |
| 1.4 to 1.6 | 11.9 | 17.6 | 19.5 | 20.6 | 17.8 | 16.2 | 9.5 |
| 1.6 to 1.8 | 8.6 | 9.0 | 9.8 | 11.7 | 10.9 | 9.4 | 7.2 |
| 1.8 to 1.9 | 6.1 | 4.9 | 5.9 | 7.0 | 7.4 | 7.0 | 6.1 |
| 1.9 and over | 5.8 | 3.7 | 4.9 | 5.3 | 6.4 | 6.8 | 6.0 |

- **Star age matters most.** The peak is +19.6 at D4000 1.4 to 1.5, against +7 for the youngest and +4.3 for the oldest.
- **Redshift** changes it by up to 9 km/s for in-between galaxies, and by 3 or less for the main young and old fifths.
- **Brightness** hardly matters for young or old galaxies (1 km/s). Bright in-between ones differ less (+9) than faint ones (+18 to +19).
- **Date of the spectrum:** under 1 km/s.

**Why (NUMERICAL, one plate in five).** In 96% of galaxies the final release 7 redshift equals that of its best-matching model. [Sloan's list](https://classic.sdss.org/dr7/algorithms/spectemplates/index.php) names number 23 as "early-type" and 28 as "luminous red galaxy". Models 24, 25 and 26 read 20 to 24 km/s lower than 28 on the same spectra. Young galaxies matched to model 24 sit +6.7 above release 18. Similar ones matched to the red model sit +30.7 above. In-between galaxies jump to the red model, which makes the hump.

## Which redshifts did the 2011 paper use?

I opened it. It says only "SDSS Data Release 7", with cluster centres and redshifts from the [GMBCG catalogue](https://arxiv.org/abs/1010.5503). It doesn't name a software version or mention redshift errors by galaxy type.

- **Central galaxies: settled.** The catalogue's redshift matches release 7's main one (`SpecObj.z`) to all five decimals for all 15,687 centres I could match. Only 7% match release 18.
- **Other galaxies: not stated.** `SpecObj.z` is the obvious choice. The main alternative is the MPA-JHU group's list, which [uses the other software](https://wwwmpa.mpa-garching.mpg.de/SDSS/DR7/raw_data.html). In Sloan's copy it gives the same ratio as release 18 (1.00), so it has release 18's fault.
- **If the authors mixed the two,** centres would carry release 7's extra 4 to 7 km/s and the others wouldn't. The paper doesn't let us tell.

## What it means for the 2011 paper and idea 1

**Continue with idea 1.** Our "drop it" line was a correction below 3 km/s, and release 7's is larger than release 18's.

This uses only the ages of galaxies in 4,811 clusters. I never averaged or printed a cluster galaxy's velocity, so the real test is still blind.

| Correction from | Release 18 | Release 7 | Release 7, also by redshift | Published -7.7 becomes |
| --- | ---: | ---: | ---: | ---: |
| DESI | -3.2 | -5.9 | -6.0 | about -14 |
| MaNGA | -4.8 | -6.4 | -7.6 | about -14 to -15 |

It's -4 to -5 near the centre and about -7 at 6 Mpc, so the fault doesn't create the published trend with radius. If anything it hides about 2 km/s of it.

**Change the draft prediction before freezing it.** It uses release 18 redshifts and expects -3.3 km/s. To test the 2011 paper it must use release 7, where I'd expect about **-6 km/s** against DESI (CONJECTURE). Keep the release 18 version for later papers such as [Sadeh and others](https://arxiv.org/abs/1410.5262), which used release 10. The person freezing it should list this report as already seen.

**Limits.**

- Most of these clusters sit near redshift 0.2 or beyond. There, I only compared release 7 with release 18, not with a neutral survey.
- The 2011 paper fitted a curve to the velocities, so a simple average may not carry over exactly.
- MaNGA and DESI still disagree by about 4 km/s on the oldest galaxies.
- Release 7 and release 18 share the same spectra. A fault in the spectra themselves would hide from the direct comparison, though not from MaNGA or DESI.

## Has anyone compared the two before?

Partly known. I searched the web on 27 December 2026 (five searches) and opened these. That's a light search, and it didn't cover papers citing them.

| Paper | What it has |
| --- | --- |
| [Release 6 paper](https://arxiv.org/abs/0707.3413), just before section 4.3 | **The average offset is known.** Release 7's software reads "systematically higher by 12 km/s due to differences in the templates". No split by galaxy type |
| [Release 8 paper](https://arxiv.org/abs/1101.1559), section 4.2 | Describes the new software. Says the two give "substantially the same results for over 98% of spectra". No offset by type |
| [Maddox and others 2013](https://arxiv.org/abs/1305.6154), sections 3.2 to 3.3 | Radio against release 7: optical is 6.9 km/s high on average, and the MPA-JHU list is better. Red galaxies sit in the wings, and they suspect older stars. Nearest to ours, but no size by age and no link to the choice of model |
| [RVSNUpy 2025](https://arxiv.org/abs/2505.01710), section 6.2 | Sloan's model spectra are 10 to 20 km/s off theoretical ones. It names models as the cause of offsets between surveys |
| [Sadeh and others 2015](https://arxiv.org/abs/1410.5262) | Suspects changes in model fitting between releases, with no size by type |

We found no earlier measurement of the release 7 offset by star age, and none tied to the 2011 paper.

## What it leaves open

- Does the 2011 signal move by about -6 km/s when the same galaxies' DESI redshifts are used? That's idea 1.
- Which other results used release 7 redshifts to better than 20 km/s between galaxy types? Radio stacking and small-scale pair speeds are the obvious places to look.

## Data and rerun

All fetched 27 December 2026. Sums are the first 16 characters of SHA-256.

| Data | Where |
| --- | --- |
| Release 7, 800,838 galaxies (`SpecObj`, `XCRedshift`) | [SkyServer DR7](https://skyserver.sdss.org/dr7/en/tools/search/sql.asp). It still answers, 60 plates at a time |
| Release 18, 866,269 galaxies, with MPA-JHU D4000 | [SkyServer DR18](https://skyserver.sdss.org/dr18/) |
| MaNGA (DR17 tables), sum 8d0d517847f3dfac | Same service |
| DESI Data Release 1, `zpix-sv3-bright.fits`, sum 85e292b857d6c307, the same file we used before | [DESI catalogues](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/) |
| GMBCG clusters, sum f66553e82454f8b7 | VizieR J/ApJS/191/254 |

Set `DATA` to an empty folder. In `scripts/`, run `fetch.sh`, `rule.py`, `checks.py`, then `cluster_meaning.py`. It needs numpy, scipy and pandas, 1.2 GB and about 15 minutes. `rule.py` was run once, before the others were written. Outputs are in `results/`.
