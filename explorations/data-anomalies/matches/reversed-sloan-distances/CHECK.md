# Check: the published Sloan distances do run backwards, but DESI used a copy that doesn't

26 December 2026. A separate agent did this from its own downloads. It got its answer before opening anything else in this folder, then read [DESI.md](DESI.md). Nobody has refereed this page.

**Verdict (NUMERICAL).** In the published Cosmicflows-4 table, the Sloan Fundamental Plane distances have the wrong sign. The catalogue lists modulus = redshift modulus **+** 5 x ratio, where equation 6 of [arXiv 2201.03112](https://arxiv.org/abs/2201.03112) has **-** 5 x ratio. We found no innocent explanation.

**What changes.** DESI's Figure 15 doesn't support the published numbers. It only makes sense if DESI compared against a version of Cosmicflows-4 where the Sloan rows run the right way. So a corrected version probably exists already. Don't say "Cosmicflows-4 is wrong" without naming the copy.

## 1. Raw sizes

We fitted the listed modulus to angular size, surface brightness, star speed (velocity dispersion) and redshift. We used only the measured angle, magnitude, speed and redshift. A Fundamental Plane distance needs about -5 for size and a plus sign for speed.

| Sample | Galaxies | Size (log angle) | Speed (log dispersion) | Bigger twin listed nearer |
|---|---|---|---|---|
| Sloan, as listed | 34,045 | **+5.70 +/- 0.01** | -5.78 +/- 0.01 | 0.5% of 44,996 pairs |
| Sloan, by equation 6 | 34,045 | -5.74 +/- 0.01 | +5.81 +/- 0.01 | 99.6% |
| Control: 6dF, as listed | 7,063 | **-5.64 +/- 0.03** | +5.38 +/- 0.03 | 99.4% of 2,323 pairs |

"Twins" are pairs with nearly the same redshift, surface brightness and speed, but different angular size. That test fits no plane.

The size is above 5 because the Sloan pipeline also corrects for its brightness limit. Below redshift 0.05, where that matters less, the listed value is +5.00 +/- 0.03.

## 2. The catalogue's own ratio

- The Zenodo notes define `logdist` as log10(dz/dH). A larger ratio means a nearer galaxy, as in equation 6. The raw sizes agree: the ratio rises with angular size (+1.187 +/- 0.001).
- The listed moduli follow `logdist_corr` with slope **+4.978** and correlation +0.9975. It should be -5.
- Scatter is 0.033 mag about +5 and 0.942 mag about -5.
- Control: the 6dF rows follow their own survey's ratio with slope **-5.057** and correlation -0.995.

## 3. Innocent explanations we tried

| Idea | Result |
|---|---|
| Wrong galaxies matched | No. We matched on PGC number. Positions differ by 0.23 arcsec (median) and 3.3 at most. For 98%, redshifts agree within 0.5 km/s. |
| Selection effect | No. The listed value is almost an exact function of the ratio, so selection can't flip it. Seven subsets give +5.0 to +6.3. |
| Different radius | No. The long-axis radius gives +5.26. |
| Surface brightness definition | It matters, but doesn't help. At fixed *magnitude*, a true distance *rises* with size (6dF: +3.16). The listed Sloan values fall (-2.83). Both versions of the test are reversed. |
| The column means something else | No. The column note says "Distance modulus", and 6dF rows in the same column behave. |
| VizieR's copying mistake | No. The journal's own table matches VizieR in all 55,877 rows, with zero difference. |

## 4. Other distances

- **Cosmicflows-3 (289 shared galaxies).** Equation 6 agrees with it: correlation +0.52 +/- 0.05. The listed values give +0.27 +/- 0.07, which looks like support for the list. It isn't, because the listed values of these galaxies already have older distances averaged in. A fit gives 0.55 x (**+**5 x ratio) + 0.44 x (Cosmicflows-3), so the Sloan part still has the wrong sign.
- **DESI's ratios.** Some are public already, as plot data in Zenodo 17602818. They agree with Sloan's ratios: +0.860 over 8,960 galaxies. Against listed moduli, a right-way-round distance should give a minus. We get **+0.858** for 8,955 Sloan galaxies but **-0.540** for 489 other Fundamental Plane galaxies.
- **Supernovae and Tully-Fisher.** Too weak to settle it. Sloan groups give -0.09 +/- 0.09 (92 with supernovae) and -0.07 +/- 0.06 (302 with Tully-Fisher).

## 5. What DESI's Figure 15 shows

Two facts fix the reading.

1. **DESI's moduli have the right sign.** The orange markers are galaxies with no Fundamental Plane distance in Cosmicflows-4, so their listed values aren't in dispute. We read 162 separate ones from the image and compared them with DESI's public ratios. With minus 5 x ratio, 32 line up at one small offset (0.01 and 0.08 mag). Other offsets give 15 at most, typically 2. With plus 5, the best is 8, which is chance level.
2. **The Sloan galaxies hug the diagonal.** If DESI had used the published values, the gap between the two would have a scatter of 0.87 mag. It would also climb to +1.9 mag at the far end. The figure's own average there is +0.24. Turning the Sloan rows round gives 0.28 mag of scatter and +0.34 at the far end.

So DESI's copy had the Sloan rows the right way round. Reading 1 rules out "both are reversed".

**Which copy?** We think it's the authors' own database, the [Extragalactic Distance Database](https://edd.ifa.hawaii.edu/catalogs/) (CONJECTURE). Its index marks the Cosmicflows-4 table "UPDATED:2023/05/02" and gives no reason. It isn't the published version. Summary figures for its group table, printed in [someone else's public notebook](https://github.com/ofeke2000/Cross-correlating-Tempel-SDSS-groups-with-Cosmicflows-4-peculiar-velocities), sit near what we get by turning the Sloan rows round:

| Group table | Largest modulus | Largest distance (Mpc) | Velocity range (km/s) |
|---|---|---|---|
| VizieR | 39.440 | 772.7 | -24,288 to 14,471 |
| VizieR, Sloan turned round | 39.683 | 864.2 | -28,932 to 12,717 |
| Authors' database | 39.649 | 850.7 | -27,617 to 13,682 |

This is a hint, not proof. Zero points moved too: a group with no Sloan galaxies went from 32.603 to 32.542. We couldn't get the rows, because downloads need an account.

## 6. Where we differ from DESI.md

- **We agree** on the raw-size result, the supernova result, and that the published copy is backwards.
- **"DESI's plotted distances agree with the list as it stands" is wrong.** They agree with a different list. DESI.md offers two explanations. The figure rules out the first (the same slip) and supports the second (a different copy).
- **DESI's ratios are partly public**, so the test doesn't have to rest on a picture.
- **The journal's table is available**, and it has the same fault as VizieR.
- **Nusser and Tully may not need redoing.** Their paper ([arXiv 2608.14265](https://arxiv.org/abs/2608.14265)) says it used the authors' database, not VizieR.

## Weakest points

- We haven't seen the authors' current rows. That a corrected copy exists is an inference from a figure and three summary numbers.
- The public DESI file covers 9,597 of the figure's 13,112 galaxies. We couldn't match single Sloan markers, only their scatter and averages.
- Neither reading fits the figure's averages perfectly. After a free offset, 0.06 mag is left if Sloan is turned round, and 0.08 for "both reversed". The orange markers separate those two, not the averages.

**What to do next.** Get the database's current table and compare one Sloan row. If it's turned round, the useful message is "the journal and VizieR copies are out of date". Then find out which papers used those copies.

We found no erratum or earlier report of this. On 26 December 2026 we ran three web searches on the catalogue's name with "erratum", "sign error" and "reversed", plus one for its database notes.

## Rerun it

`sh check/fetch.sh DATA`, then `raw_test.py`, `independent.py`, `versions.py` and `figure15.py` in `check/` (each takes seconds). Give each one the DATA folder. `figure15.py` also needs the PNG from DESI's arXiv source, which `fetch.sh` puts in `DATA/desi/figures/`. Keep DATA outside the repo.
