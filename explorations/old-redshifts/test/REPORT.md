# P16 and P17 tested against DESI

27 to 28 December 2026. One independent tester, who had no part in the forecasts. No referee has checked this test. Status: NUMERICAL. It's about software faults, not new physics, and it doesn't meet our bar.

## Verdict

- **P16 (clusters): no result.** The shift for release 7 is **-6.5 ± 1.65 km/s**, close to the -6 predicted and 3.9 errors below zero. But the frozen rule needed an error of 1.5 or less, and we missed it. Release 18 gives -4.2 ± 1.4, and its limit was 1.0. So neither counts as a pass or a fail.
- **P17 (BOSS): inside the predicted range, and the 2017 paper is cleared of this fault.** Bright minus faint is **+0.04 ± 0.26 km/s**, where 3.3 was needed to fake the signal.

| | Predicted | Pass mark | Measured | Sample | Outcome |
| --- | ---: | --- | ---: | --- | --- |
| P16, release 7 (decides) | -6 | -3 to -9, 3 errors below zero, error up to 1.5 | -6.46 ± 1.65 | 1,901 centres, 7,540 pairs | **No result** |
| P16, release 18 | -3.3 | -1.8 to -5.0, 3 errors below zero, error up to 1.0 | -4.15 ± 1.38 | 1,889 centres, 7,482 pairs | **No result** |
| P17, i band | -1 ± 1.5 | -4 to +2, error up to 0.5; cleared if within 1.2 of zero | +0.04 ± 0.26 | 172,781 galaxies | **Pass, and cleared** |

**P16 was close, and my choice of error decided it.** [The plan](PLAN.md) said to work the error out two ways and use the larger. Resampling clusters gives 1.65. Resampling patches of sky gives 1.498, which would have been a pass. I fixed the rule first, so it stands.

## The plan, and what departed from it

The plan was written before I had any DESI redshifts of these galaxies. Both headline numbers were run once, with the planned choices.

- **The dry run failed at first.** It gave back -0.6 for a planted -6. The dry-run script had kept the few wild redshifts that the real test drops. I fixed that script only. It then gave back -6.06, -3.32 and 0 within 0.25, and the errors agreed with the scatter between shuffles to about 20%. P17's dry run worked first time.
- **I knew the P16 error would probably be too big.** The dry run showed about 1.8. I ran the plan anyway rather than change it.
- **Sky left out.** The plan drops all 36 large sky pixels in the file P05 used. P05 only had matches in 30. Dropping just those gives -6.30 ± 1.57, still no result.
- Nobody watched the order of work, and the plan wasn't pushed before the test. The order rests on this report and the file times.

## Errors in the forecasts

1. **The expected error for P16 was half the real one.** The forecast said 0.8, from a scatter of 20 km/s and centres worth about 800 after weighting. Its guess of 1,900 centres was right. But a pair scatters by 51 km/s (45 for release 18), and a few rich nearby clusters hold most pairs, so the centres are worth only about 290. The limits of 1.5 and 1.0 were never likely to be met.
2. **The fault isn't the same at all redshifts.** Both forecasts carried a correction by star age, measured below redshift 0.2, out to the more distant clusters. In DESI's main survey it fades. Above redshift 0.2 I expect only about -1 km/s, for either release. This hardly moves the total, because nearer clusters hold most of the pairs.
3. **The rough model for P17 isn't checked here.** I took its 3.3 km/s as given.

## P16 checks, after the verdict

These can't rescue it. They say whether the number looks sound.

| Check | Release 7 | Release 18 |
| --- | ---: | ---: |
| Pairs clipped at 4 times the scatter | -6.6 ± 1.6 | -4.1 ± 1.3 |
| Median | -6.5 ± 1.7 | -3.9 ± 1.7 |
| Drop differences over 100 km/s | -6.1 ± 1.6 | -3.8 ± 1.3 |
| Drop differences over 50 km/s | -4.8 ± 1.7 | -2.8 ± 1.4 |
| Drop only differences over 3,000 km/s | -7.9 ± 2.1 | -5.7 ± 1.7 |
| Every cluster given equal weight | -4.3 ± 1.4 | -3.3 ± 1.3 |
| Four or more others, as in the forecast | -8.2 ± 2.4 | -5.2 ± 1.9 |
| Pairs chosen with DESI redshifts | -6.5 ± 1.6 | -4.1 ± 1.4 |
| One Sloan spectrum each, no repeats | -6.6 ± 1.8 | not run |
| One DESI tile each | -6.4 ± 1.7 | -4.1 ± 1.5 |
| Both on the same DESI tile and spectrograph | -6.9 ± 1.9 | -5.3 ± 1.6 |
| Both on the same Sloan plate | -7.4 ± 1.5 | not run |
| Biggest sample: dark-time redshifts added, only P05's small patches left out | -6.2 ± 1.25 | -3.1 ± 1.1 |

- **The biggest sample isn't a pass.** I built it after seeing the answer. It shows that a new test with more data could settle this.
- **Distance from the centre:** -5.2, -5.4, -6.1 and -8.0 for release 7, from the middle to 6 Mpc (errors about 2). The fault doesn't explain the published trend away. It could add to it.
- **Redshift:** for release 7, -8.7 ± 3.8, -4.7 ± 3.0, -11.3 ± 2.6 and -2.7 ± 1.7, from near (under 0.13) to far (over 0.22).
- **Star age:** if the centre has old stars (D4000 over 1.9) the shift is -9.0 ± 2.0. If not, it's -1.0 ± 2.5. When both galaxies are old it's -2.6 ± 2.0. When the other galaxy is middling (1.4 to 1.6) it's -23.5 ± 2.7. That's the pattern the fault predicts.
- **Centres and others alone** (DESI minus Sloan, each galaxy counted once): release 7, -0.9 ± 1.0 and -5.1 ± 0.5. Release 18, +5.2 ± 1.0 and +3.3 ± 0.4.
- **Star age accounts for all of it.** I measured the offset by star age and redshift from other DESI galaxies, in none of these pairs. That predicts -5.8 for these pairs, and the measurement is -0.7 ± 1.7 from it. For release 18 it predicts -3.0, and the difference is -1.2 ± 1.4.
- **DESI's galaxies are typical.** 67% of tested centres are in the oldest group, against 72% of all centres. For the others it's 34% and 32%. Counting every GMBCG pair, the same method gives -5.8 (release 7) and -3.0 (release 18). That's a prediction from ages, not a measurement.
- **Tiles hardly matter.** DESI tiles differ by about 1.1 km/s and Sloan plates by about 1.3, once star age is removed.

## What this means for -7.7 ± 3.0

**The test gives no licence to correct the 2011 number.** The frozen rule wasn't met.

As a guide only: a shift of -6.5 ± 1.65 would turn -7.7 ± 3.0 into about -14 ± 3.4. That holds only if three things are true, and we can't confirm them.

- **The other galaxies' redshifts came from release 7's main list.** [The paper](https://arxiv.org/abs/1109.6571) doesn't say. If they came from the MPA-JHU list, which behaves like release 18, while centres stayed on release 7, the shift is **+1.9 ± 1.5** instead. Then -7.7 would shrink slightly, to about -6. So the direction of the correction depends on a detail the paper leaves out.
- **A fitted centre moves like an average.** The paper fitted a bell curve plus a flat background within 4,000 km/s. I averaged pairs within 1,500 km/s.
- **The overlap stands for their sample.** They used 7,800 clusters. Mine is 1,901, slightly farther away. Star ages say it's typical, but the sample selection isn't theirs.

I didn't redo their measurement. Nothing here says that their detection is wrong.

## P17 checks, after the verdict

| Band | Bright minus faint, km/s | With a rough band-shift correction |
| --- | ---: | ---: |
| u | +0.94 ± 0.24 | +0.99 |
| g | +1.71 ± 0.24 | +1.74 |
| r | +0.53 ± 0.26 | +0.55 |
| **i (decides)** | **+0.04 ± 0.26** | **+0.06** |
| z | -0.75 ± 0.26 | -0.85 |

- **Every band is under 2 km/s,** so none fakes more than about half the 2017 signal. But g is above 1.2, so it isn't cleared in the same sense. The paper's own g result was only 1.4 sigma.
- **There's a real trend with redshift in the i band.** From near to far: -1.9 ± 0.8, -1.2 ± 0.6, +1.0 ± 0.5, +0.6 ± 0.6, +1.5 ± 0.5. Chance gives a spread like that about 1 time in 4,000. So part of the zero is cancellation. I looked for this after the test.
- **Colour matters more than brightness.** Red galaxies minus blue ones is -2.3 ± 0.2.
- **Other choices agree.** Medians +0.2 ± 0.3; BOSS spectra only +0.06; the paper's weights +0.05; north +0.1, south -0.1 ± 0.5; a different type of brightness (model magnitudes) -0.5 ± 0.25; wild redshifts kept up to 3,000 km/s +0.3 ± 0.3.
- **DESI measured 27% of the bright half and 19% of the faint half.** Reweighting to match all of CMASS by redshift, brightness and colour gives +0.13 ± 0.27.
- **Sample check:** I get 765,551 CMASS galaxies, and [the paper](https://arxiv.org/abs/1709.07855) has 765,433.

## Limits

- If Sloan and DESI disagree, this can't say which is wrong. It also can't see a fault they share.
- The bigger P16 error comes from few effective clusters, not from noise in DESI.
- The 2017 paper doesn't give its brightness corrections, so my halves aren't exactly theirs.
- I didn't look for papers that have already done either comparison.

## What it leaves open

- Is the P16 shift real at an error under 1.5? It needs a new prediction, frozen first, on clusters not used here. Any new one should set its limits from the scatter above.
- Did the 2011 authors take the other galaxies' redshifts from release 7's main list or the MPA-JHU one? That decides which way the correction goes.
- Why does BOSS minus DESI change with colour and redshift? It matters for anyone splitting these galaxies by colour to look for a gravity signal.

## Data and rerun

DESI files are dated 10 July 2026 and were read on 27 December 2026 from [the public folder](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/). I streamed them and kept a few columns. All four full checksums match DESI's own list ([full sums](results/desi_checksums.txt)).

| Data | Rows | Checksum starts |
| --- | ---: | --- |
| DESI `zpix-main-bright.fits` | 11,020,470 | sha256 127dcc30c54da827 |
| DESI `zpix-main-dark.fits` | 12,778,525 | sha256 da8cc3f8fd7e1c83 |
| DESI `zpix-sv3-bright.fits` (P05's file) | 729,898 | sha256 85e292b857d6c307 |
| DESI `ztile-main-bright-cumulative.fits` (tile checks) | 11,318,500 | sha256 8b2c363499e2e1c5 |
| [BOSS DR12v5 CMASS](https://data.sdss.org/sas/dr12/boss/lss/), north and south | 849,637 | sha1 9c33fab5416b, 0ae0699b7107 (match Sloan's list) |
| [Sloan release 7](https://skyserver.sdss.org/dr7/) galaxies | 801,378 | query |
| [Sloan release 18](https://skyserver.sdss.org/dr18/) galaxies, plates up to 3100 | 970,748 | query |
| [GMBCG clusters](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/191/254) | 55,424 | sha256 f66553e82454f8b7 |

Chance matches: 182 of 264,372 for P16, and 124 of 173,205 for P17.

Set `DATA` to an empty folder and `PY` to a Python with numpy, scipy and pandas. From `scripts/`, run `fetch_sloan.sh`, `fetch_desi.sh` (32 GB read, 3 GB kept, about 45 minutes), then `dry16.py`, `dry17.py`, `p16.py`, `p17.py`, `more16.py`, `more17.py`, `ages16.py` and `patches16.py`. Outputs are in `results/`. I deleted the downloads afterwards.
