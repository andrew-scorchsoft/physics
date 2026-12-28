# Test plan for P16 and P17

Written 27 December 2026 by the independent tester, before computing either headline number. When I wrote this, the DESI files were still downloading and I had seen no DESI redshift of any of these galaxies. I had read both predictions, both forecast reports, P05's result, and the scripts behind them.

The frozen text decides the claims and the pass marks. This file only fills in what it leaves open. My code is new. I reuse the earlier Sloan queries, with extra columns.

## P16: clusters

| Left open | My choice |
| --- | --- |
| Release 7 galaxies | `SpecObj` with `specClass` = 2 (galaxy), redshift `z`. No further quality cut |
| Release 18 redshift | The same spectrum (plate, date, fibre) in `SpecObjAll`, `zWarning` = 0. I use `SpecObjAll`, because `SpecObj` loses old spectra that BOSS later repeated |
| Centre | Every GMBCG cluster with a spectroscopic redshift in the catalogue (no redshift range), matched to the nearest release 7 galaxy within 2 arcsec and 0.01 in redshift. Two clusters can't share a centre |
| Other galaxies | Release 7 galaxies within 6 Mpc (physical, H0 = 70, matter 0.3, flat) and 1,500 km/s of the centre, using release 7 redshifts for both. Centres of other clusters may count. Anything within 2 arcsec of the centre doesn't |
| Clusters with few others | Kept, down to one. The forecast needed four, but the frozen text doesn't |
| DESI | `zpix-main-bright` only. `ZWARN` = 0, `SPECTYPE` = GALAXY, `DELTACHI2` > 40, `COADD_FIBERSTATUS` = 0 (P05's cuts). One row per target, the one with the highest `DELTACHI2`. `ZCAT_PRIMARY` isn't required, because that would drop targets with a better dark-time spectrum |
| Match | Mutual nearest within 1.5 arcsec. Chance matches counted by moving DESI 1 arcmin |
| Sky left out | Every nside-8 HEALPix pixel holding a good galaxy in the file P05 used. A pair goes if either galaxy is in one |
| Bad redshifts | Drop a galaxy if DESI and that Sloan release differ by more than 300 km/s, which is 0.001(1+z), as in P17. No other clipping |
| The number | For each pair, c x [(DESI minus Sloan) for the other galaxy, less the same for the centre] / (1 + centre redshift). Plain mean over pairs, every pair equal |
| Release 18 number | The same pairs, where both galaxies also have a good release 18 redshift |
| Error | Resample clusters, and separately nside-8 sky pixels, 1,000 times each. Use the larger |

**Reading the result.** First "no result" (under 300 centres with at least one pair, or an error above 1.5 or 1.0). Then pass: -3 to -9 and at least 3 errors below zero (release 18: -1.8 to -5.0, same rule). Then fail: outside the range. In the range but under 3 errors is "not passed, not failed". Release 7 decides P16.

## P17: BOSS

| Left open | My choice |
| --- | --- |
| Sample | DR12v5 CMASS, north and south together, 0.44 < z < 0.70 as in the paper, every row with a redshift, including those BOSS took from older Sloan data. The paper has 765,433 galaxies, so the count is a check |
| Brightness | i-band cmodel flux, built as FRACPSF x DEVFLUX + (1 - FRACPSF) x EXPFLUX, corrected for dust, then turned into absolute magnitude. The paper corrects for band shift and evolution to z = 0.55 but doesn't give the numbers, so I leave that out |
| Median | In each 0.01 redshift step, from the whole CMASS sample, before matching to DESI |
| DESI | `zpix-main-dark` only. `ZWARN` = 0, `SPECTYPE` = GALAXY, `DELTACHI2` > 15 (DESI's own cut for these galaxies), `COADD_FIBERSTATUS` = 0. One row per target |
| Match | Mutual nearest within 1.5 arcsec |
| The number | Mean of c x (BOSS minus DESI)/(1 + DESI redshift) in the bright half, less the faint half, no weights. Drop differences above 0.001(1+z) |
| Error | Resample galaxies, and separately nside-8 sky pixels, 1,000 times each. Use the larger |

**Reading the result.** "No result" if the error is above 0.5. Fail if above +2 or below -4. Otherwise it's inside the allowed range, and "cleared" only between -1.2 and +1.2. The prediction itself was -1 +/- 1.5, so I'll also say how the number compares with that.

## Dry run, before either number

Shuffle the redshift differences among the matched galaxies, which destroys any link with galaxy type. Then add a known shift to each centre (or to the bright half): 0 and 6 km/s for release 7, 0 and 3.3 for release 18, and 0, -1 and +3.3 for P17. 200 shuffles each. The code must give the shift back within its error, and the scatter between shuffles must agree with the quoted error to about 25%.

## Checks afterwards, none of which can change the verdict

- Both: the two kinds of resampling, other clips (none, 200 km/s, 4 sigma, median), tighter matching.
- P16: by radius, redshift and D4000; centres and others separately; one pair-weight per cluster; four or more others; DESI redshifts to choose the pairs; leaving out only the small patches P05 really covered; adding DESI dark-time redshifts; both galaxies on the same DESI tile; Sloan galaxies with a single exposure set against repeats; tile-to-tile offsets; ages of the galaxies DESI happened to observe against the whole cluster sample.
- P17: the other four bands, halves matched in redshift, model instead of cmodel flux, z near 0.55 where the band-shift correction vanishes, BOSS spectra only, north and south, the paper's weights.
