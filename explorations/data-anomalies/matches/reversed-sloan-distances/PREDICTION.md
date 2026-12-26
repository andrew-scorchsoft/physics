# Prediction: Sloan galaxies in Cosmicflows-4 will seem to move the wrong way

Written 26 December 2026 by the matcher, before anyone here compared these datasets. Someone else must test it. Status: untested, CONJECTURE.

**This is about a possible catalogue mistake, not new physics.**

## The idea

Cosmicflows-4 lists 55,877 galaxy distances. Our [galaxies team](../../galaxies/README.md) found that about 34,000 of them, from the Sloan survey, seem to have been worked out with a plus sign where the source paper has a minus. If so, every galaxy that is nearer than its redshift suggests is listed as farther, and its motion is reversed.

Gravity gives a separate way to check. Astronomers have mapped where galaxies are (the 2M++ survey) and worked out how that matter should pull its neighbours around. This map doesn't use galaxy sizes or star speeds. If the sign is wrong, the Sloan distances should disagree with the map **in direction**, while the southern 6dF distances agree with it.

## Numbers fixed from the first dataset

- Listed distance modulus = modulus from the redshift **+4.98** x (source ratio). The source paper, [Howlett and others 2022](https://arxiv.org/abs/2201.03112), equation 6, has **-5**. For 6dF it is -5.03.
- **It isn't VizieR's fault.** The [Cosmicflows-4 paper](https://arxiv.org/abs/2209.11238) prints ten rich groups in its Table 3, and nine are mostly Sloan galaxies. The printed distances follow the plus sign (scatter 0.019 mag), not the minus sign (0.148 mag). Rerun with `../scripts/printed_groups.py`. One run by one agent, so check it too.
- With the right sign, [Said and others 2020](https://arxiv.org/abs/2007.04993) already compared Sloan and 6dF galaxies with the 2M++ map. They found growth strengths of 0.314 (+0.031, -0.047) and 0.372 (+0.034, -0.050). The map assumes about 0.43, so the expected slopes are 0.73 and 0.86.

## What the second dataset must show

| Sample | Slope of measured against predicted motion |
| --- | --- |
| **Sloan galaxies as listed in Cosmicflows-4** | **-0.73 ± 0.19** |
| 6dF galaxies as listed (control) | +0.86 ± 0.22 |
| If our sign claim is wrong, Sloan | about +0.73 |

The Sloan error combines 0.13 from noise (15,526 galaxies, 0.098 dex each, about 160 km/s of predicted motion), 0.10 from the growth strengths and 0.10 allowed for method. The 6dF error uses 0.17 for noise.

## How to compute it

1. **Distances.** VizieR J/ApJ/944/94, table 2: `DMfp`, `e_DMfp`, `Vcmb`, position, `PGC`. "Sloan" means the PGC number is in `SDSS_PV_public.dat` (Zenodo 6824749). "6dF" means the galaxy matches J/MNRAS/445/2677 within 5 arcseconds.
2. **Predicted motions.** The 2M++ map of [Carrick and others 2015](https://arxiv.org/abs/1504.04627), packaged as `2MPP_redshift.txt` in [KSaid-1/pvhub](https://github.com/KSaid-1/pvhub) (MIT licence for the code, 118,643,392 bytes, SHA-256 starts cc39a3db). It uses Git LFS, so fetch it from `media.githubusercontent.com/media/KSaid-1/pvhub/main/data/`. Read the grid with your own code. Column `vproj_2MPP` is the line-of-sight speed, with cells of 312.5 km/s in supergalactic coordinates, looked up at the galaxy's redshift. Confirm that the map has a growth strength of 0.43 built in. If it's different, scale the expected slopes to match before looking.
3. **Cuts.** `Vcmb` from 3,000 to 19,900 km/s and inside the map. Matter density 0.31, H0 = 75.
4. **Measured value.** y = [modulus(Vcmb/c) - DMfp]/5. Drop any y more than 0.5 from the median.
5. **Predicted value.** x = log10[d(z)/d(zbar)], with comoving distances, 1+zbar = (1+z)/(1+v/c), and v the map's speed.
6. **Fit** y = a + b x + c z + e z squared, weighted by (e_DMfp/5) to the power -2. **b is the statistic.** Get its error from 1,000 resamplings of 10-degree sky cells.
7. **Before the real run,** scramble x among galaxies of similar redshift (b should be about 0), then plant slopes of +0.73 and -0.73 and check that you recover them.
8. **Second map, run once.** Repeat with `2MRS_redshift.txt` from the same package (Lilow and Nusser 2021). It leans less on Sloan redshifts. Only the sign counts.

## What decides it

- **Pass:** b between -1.10 and -0.36, at least 3 of its own errors below zero, and the 6dF slope positive by at least 2.
- **Fail:** any other b while the 6dF control works. If b is positive, our reading of the sign is wrong. Mark the galaxies team's find FALSE.
- **No result:** the 6dF control fails, or the planted slopes don't come back.

Flipping the sign by hand must turn b into about -b. That's arithmetic, so don't count it as extra evidence.

## Reasons to doubt it

**Two published papers seem to disagree with us.** We found them before writing this.

- [Mundow and Nusser](https://arxiv.org/abs/2611.04830) (November 2026, section 6.6) compared 3,605 Cosmicflows-4 groups, mostly Sloan, with motions predicted from DESI. Their slope is **+0.84 ± 0.38**, using the catalogue's `Vpds` column. A reversed catalogue should give about -0.7, which is 4 of their errors away. They say their errors don't cover everything.
- [Watkins and others](https://arxiv.org/abs/2512.03168) (version 5, August 2026) compared 23,441 groups with the same 2M++ map and found that they agree well. They don't split off the Sloan part.

If ours passes, those results need explaining. If ours fails, they explain why. In the VizieR copy we hold, `Vpds` does run backwards: its correlation with the source ratio is -0.955 for 15,834 one-galaxy Sloan groups.

**What isn't blind.** If the listed values really are reversed copies and Said's result holds, a pass nearly follows. The new information is whether gravity agrees about which sign is right.

**Rivals.** Noise, or distances with no information, would give a slope near zero. Errors in where galaxies are placed can shrink a slope but shouldn't turn a strong positive one negative. We know of no ordinary physics that reverses only the Sloan part.

**Independence.** 2M++ takes some of its redshifts from Sloan, so redshifts are shared. Sizes, star speeds and distance formulas aren't.

## If it passes

Tell the catalogue's authors before publishing anything, which is a person's decision. Any flow map that uses the Sloan part would need redoing. If it fails, say so just as clearly.
