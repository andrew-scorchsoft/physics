# Prediction: DESI will show that old galaxies' Sloan redshifts are 15 km/s too low

Written 26 December 2026 by the matcher, before anyone here compared these datasets this way. Someone else must test it. Status: untested, CONJECTURE.

**This is about a software fault, not new physics.**

## The idea

A redshift is measured by sliding a model spectrum along the real one. Our [galaxies team](../../galaxies/README.md) found that the older Sloan redshifts read low, by more when a galaxy's stars are older. The likely cause is the model spectra in Sloan's software. If so, another telescope with other software should find the same gap, of the same size, for the same kinds of galaxy.

DESI is that test. It has a different telescope, spectrographs and redshift software.

## Numbers fixed from the first dataset

"D4000" is a break in a galaxy's spectrum that grows with the age of its stars. We remeasured the MaNGA result using Sloan's own published D4000 (`galSpecIndx.d4000_n`), so the test can use the same yardstick. Rerun with `../scripts/fix_redshift_numbers.py`.

| D4000 | MaNGA minus old Sloan redshift, km/s | Galaxies |
| --- | --- | --- |
| 1.0 to 1.4 (young) | -0.39 ± 0.29 | 1,766 |
| 1.4 to 1.6 | +1.61 ± 0.37 | 1,101 |
| 1.6 to 1.8 | +5.09 ± 0.31 | 1,160 |
| 1.8 to 1.9 | +9.17 ± 0.31 | 978 |
| 1.9 to 2.1 (old) | +14.75 ± 0.27 | 1,655 |

## What the second dataset must show

**Statistic: the mean of c(z_DESI - z_Sloan)/(1+z) for old galaxies, minus the same for young ones. Prediction: +15.1 ± 5 km/s.**

The first dataset's own error is 0.4. The other 5 is our allowance for flaws in MaNGA's and DESI's model spectra. Radio telescopes put the gap for old galaxies alone at 13.4 ± 2.3 (65 galaxies), which is similar but not the same statistic. Using a difference cancels any constant offset between the surveys.

Two further checks, which don't decide the result:

- The five bins should rise in order.
- Among galaxies with D4000 above 1.8, the gap should grow with the speed of their stars: 8.8, 11.0, 14.1 and 20.6 km/s (plus any constant offset) for Sloan `velDisp` of 70-150, 150-200, 200-250 and 250-400 km/s.

## How to compute it

1. **DESI.** Data Release 1, `zpix-sv3-bright.fits` (737,565,120 bytes), from [the public catalogue folder](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/). Keep `ZWARN` = 0, `SPECTYPE` = GALAXY, `DELTACHI2` above 40 and `COADD_FIBERSTATUS` = 0. Keep one row per target. We've read only the column names.
2. **Old Sloan.** SkyServer DR18 `SpecObj` joined to `galSpecIndx`, plates up to 3100 only, class GALAXY, `zWarning` = 0, redshift 0.02 to 0.15. These are the original Sloan spectrographs. **Don't include BOSS spectra.**
3. **Match** within 1 arcsecond. Drop differences over 200 km/s, then clip at 4 times the scatter (from the median absolute deviation) in each bin, as the first dataset did.
4. **Errors** from resampling DESI's sky patches (HEALPix, nside 8).
5. **Before the real run,** shuffle D4000 among galaxies of similar redshift (the answer should be about 0), and plant a 15 km/s gap.

We expect roughly 1,000 old and 3,000 young matches, from Sloan's average density. That should give an error under 1 km/s. We haven't counted them. If either group has fewer than 200, add `zpix-special-bright.fits`, then stop.

## What decides it

- **Pass:** between +10 and +20 km/s, and at least 5 of its own errors above zero.
- **Fail:** anything else, once the planted signal has come back. Below +7.5, less than half the effect is there.
- **No result:** too few matches, or the planted signal is lost.

A failure near zero would mean either that Sloan isn't at fault or that DESI's software has the same flaw. Radio redshifts would have to settle which.

## Reasons to doubt it

**A published number leans against it.** DESI's [sample paper](https://arxiv.org/abs/2411.12020) compares its nearby galaxies with redshifts labelled BOSS. The mean Sloan minus DESI difference is 4 x 10^-6, about 1 km/s, and for more distant red galaxies it's about 4 km/s. Those galaxies are mostly old, so a 15 km/s fault shared by BOSS should have shown. It doesn't rule this prediction out. BOSS used newer spectrographs and may have used different model spectra, and the paper doesn't split by age or compare old with young. But some of those redshifts may come from the older instrument, so it's a real warning.

**It isn't fully independent.** The accused Sloan redshifts appear in both comparisons. What changes is the instrument and software they're compared with.

**Rivals.** Correct Sloan redshifts give zero. Gravity's own effect on starlight is the same for both telescopes, so it cancels. Fibre size and pointing add scatter, but we know of no reason for them to follow stellar age by 15 km/s.

**Already known?** [Sadeh and others](https://arxiv.org/abs/1410.5262) suspected that changes in template fitting caused a small shift between Sloan releases. Four web searches on 26 December 2026 turned up no DESI-against-Sloan comparison split by stellar age. That was a short search.

## Why it matters

Tests of gravity in galaxy clusters look for a shift of about 10 km/s between the central galaxy and the rest. Central galaxies have old, fast-moving stars, so this fault could be as big as the signal.
