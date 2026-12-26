# Result: failed as written, though the Sloan motions do point the wrong way

Tested 26 December 2026 by an agent that had no part in the prediction. NUMERICAL. Nobody else has checked this yet.

**The prediction failed.** It needed a slope between -1.10 and -0.36, at least 3 of its own errors below zero. We got **-0.353 ± 0.146**, which misses the range by a hair and is only 2.4 errors below zero.

**That doesn't rescue the catalogue.** A correct one should have given about +0.73, and we're more than 4 errors from that. So this test can't confirm the reversed sign, but it leans that way and gives no support to the usual one. The prediction says to mark the galaxies team's find FALSE if the slope is positive. It isn't.

## The one locked run

A slope of +1 would mean galaxies move exactly as the map predicts. Zero means no link. Negative means they seem to move the opposite way.

| Map | Galaxies | Number used | Predicted slope | Found | Errors from zero |
| --- | --- | --- | --- | --- | --- |
| **2M++ (the test)** | **Sloan** | 14,316 | -0.73 ± 0.19 | **-0.353 ± 0.146** | **-2.4** |
| 2M++ | 6dF, the control | 7,031 | +0.86 ± 0.22 | +0.324 ± 0.127 | +2.5 |
| 2MRS (sign only) | Sloan | 14,316 | negative | -0.376 ± 0.128 | -2.9 |
| 2MRS (sign only) | 6dF | 7,031 | positive | +0.700 ± 0.143 | +4.9 |

- **The control passed** its rule (positive by at least 2 errors), so this counts as a fail and not as "no result".
- **But the control came out weak.** It should have been about 0.86 and was 0.32. The recipe shrinks slopes, which probably hurt the Sloan number too.
- **Sloan and 6dF disagree** by 0.68 ± 0.19, or 3.5 errors, on the same map with the same code.

A second script with its own file reading, coordinates and distances gave -0.353 and +0.324 again (`results/second_code.csv`). The same agent wrote both.

## Checks before the run

- Made-up galaxies with known speeds gave a slope of +1.000, so the arithmetic has the right sign.
- The map's speed column is outward motion, matching its own velocity arrows to 0.0001 km/s.
- The map has a growth strength of 0.43 built in. [Said and others](https://arxiv.org/abs/2007.04993) and [Carr and others](https://arxiv.org/abs/2112.01471) say so, and its motions are 1.36 times those of the package's 0.314 version, where 1.37 is expected.
- Scrambled data gave -0.03 for Sloan and +0.09 for 6dF. Those small offsets are well inside the final errors.
- Planted slopes of +0.73 and -0.73 came back as +0.69 and -0.76. For 6dF, +0.86 came back as +0.94.
- **Our planted test was too hopeful.** It had errors of about 0.08 to 0.09, but the real Sloan error was 0.146. Scrambling destroys the motions that neighbouring galaxies share, and those make the real answer less certain.

## Could something ordinary do this?

We looked at these after the answer, so they **can't change the verdict**. All of them are in `results/after.csv`.

| Check | Sloan | 6dF |
| --- | --- | --- |
| As locked | -0.35 ± 0.15 | +0.32 ± 0.13 |
| Only galaxies alone in their group | -0.55 ± 0.19 | +0.88 ± 0.16 |
| Group redshifts used throughout | -0.51 ± 0.15 | +0.78 ± 0.15 |
| Sky-wide tilt also fitted | -0.34 ± 0.15 | +0.13 ± 0.13 |
| Nearer than 10,000 km/s | -0.36 ± 0.21 | +0.23 ± 0.15 |
| Farther than 10,000 km/s | -0.38 ± 0.15 | +0.35 ± 0.19 |
| Leaving out any one patch of sky | -0.50 to -0.31 | +0.30 to +0.42 |

- **Galaxies buzzing around inside clusters** explain the weak control. Their own speeds put them in the wrong place on the map. Remove that and 6dF lands close to its expected 0.86. Sloan gets more negative, not less, so this isn't what makes it negative.
- **A bad map in the Sloan part of the sky** doesn't fit. Spiral galaxies there, with distances measured another way, give +0.37 ± 0.13.
- **One odd patch of sky** doesn't fit either. No single patch drives it.
- **Plain chance** can't be ruled out. A slope 2.4 errors below zero happens by luck now and then. Chance would also have to explain the gap from +0.73.
- **A sky-wide tilt** leaves Sloan alone but weakens the control to under 1 error. So part of the 6dF signal is one large shared flow, and that control isn't as solid as we'd like.

We found no ordinary cause that turns a correct Sloan catalogue negative. We did confirm that the listed values are close to a mirror image of the source ratios: they cancel to 0.010, where the ratios themselves spread by 0.095. The source ratios give +0.25 ± 0.20 on the same galaxies. That's mostly the same arithmetic, so it isn't extra evidence.

**Using group redshifts would have met the pass rule (-0.51, 3.4 errors).** We're not claiming that. We picked it after seeing the answer, so it needs new data.

## The two papers that seemed to disagree

- **[Watkins and others](https://arxiv.org/abs/2512.03168)** averaged all groups together. When we do that we also find good agreement, +0.68 ± 0.08. Split it and mostly-Sloan groups give -0.31 ± 0.12, while groups with no Sloan galaxies give +0.82 ± 0.10. The good part hides the bad part.
- **[Mundow and Nusser](https://arxiv.org/abs/2611.04830)** (section 6.6) found +0.84 ± 0.38 for 3,605 mostly Sloan groups. With the same `Vpds` column we get -0.31 ± 0.12, about 2.9 errors away. They used a different map, built from DESI, and two cones of sky. We haven't explained the gap, and it counts against the reversed-sign idea.

## What should happen next

1. Keep the galaxies team's find as NUMERICAL. Don't upgrade it because of this test, and don't mark it FALSE.
2. Write a new prediction that uses group redshifts, and test it on data not used here. A motion map built from DESI would do.
3. Get the original Cosmicflows-4 table. It would settle the sign far faster than any motion map.

## Limits

- We used 14,316 Sloan galaxies, not the 15,526 the prediction expected. The stated cuts leave 14,331, the map's edge removes 15, and we don't know where the larger number came from.
- 45 galaxies are in both samples, because the definitions overlap.
- "Expected" slopes come from one paper, Said and others (2020).
- The 2MRS map has a few cells with wild speeds (up to 8,900 km/s inwards). Tiny position changes move its Sloan slope between -0.37 and -0.41. The sign doesn't change.

## Sources

Fetched 26 December 2026. Nothing is stored here. Sums are the start of the SHA-256.

| Data | Where and version | Who made it, and how to cite | Terms | Sum |
| --- | --- | --- | --- | --- |
| Cosmicflows-4 galaxies and groups | [VizieR J/ApJ/944/94](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJ/944/94), Harvard mirror | Tully et al. 2023, ApJ 944, 94 | VizieR: free for research, cite the paper | ae38fa41, b047178c |
| Sloan distances | [Zenodo 6824749](https://doi.org/10.5281/zenodo.6824749) | Howlett et al. 2022, MNRAS 515, 953 | CC BY 4.0 | a48cfd9a |
| 6dF distances | VizieR J/MNRAS/445/2677, Harvard mirror | Springob et al. 2014, MNRAS 445, 2677 | VizieR, as above | b51138e6 |
| 2M++ motions, `2MPP_redshift.txt` | [pvhub](https://github.com/KSaid-1/pvhub), `main`, May 2024 | Carrick et al. 2015, MNRAS 450, 317; Carr et al., arXiv:2112.01471 | MIT for the package | cc39a3db |
| Same map at 0.314, `2MPP_SDSS.txt` (check only) | Same | Said et al. 2020, MNRAS 497, 1275 | Same | 6bcde106 |
| 2MRS motions, `2MRS_redshift.txt` | Same | Lilow and Nusser 2021, MNRAS 507, 1557 | Same | 99eb6cc7 |

VizieR writes the time into each file, so its sums change with every download. Terms for VizieR and Zenodo are as the [galaxies team recorded them](../../galaxies/SOURCES.md). No server refused us.

## Files

Set `FLOWDATA` to a download folder and run these from `scripts/`: `fetch.sh`, then `run.py check`, `run.py real` (which refuses to run twice), `after.py` and `second_code.py`. `flow.py` holds the shared code. Tables are in `results/`.
