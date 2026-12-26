# Claims locked before opening the hidden half

Written 26 December 2026, after 45 tests on the open half (see TESTS.csv) and before any residual, colour, offset or duplicate comparison was computed on the hidden half. The split is in SPLIT.csv, made by `scripts/02_split.py` with seed 20261226. The code that computes each statistic is in `scripts/tests.py` under the same ID.

Each claim is run **once** on the hidden half by `scripts/06_run_hidden.py`. It passes only if the hidden p-value is below 0.05 **and** the direction matches. For the corrected odds we multiply the hidden p-value by 45, the number of tests tried. That is stricter than needed, as only six are being run, so we give that figure too.

What was already known when we locked: the whole-sample fit quality of all three catalogues (used to check we read the files properly), and the published literature. D14 and P21 were looked at in more detail on the open half before locking.

| ID | Exact claim | Statistic on the hidden half | Direction needed |
| --- | --- | --- | --- |
| P11 | Pantheon+ supernovae whose light curves fit the template badly look brighter than they should | GLS slope of residual on ln(FITCHI2/NDOF), one light curve per supernova, survey offsets and matter density refitted, shuffled within survey and redshift thirds | Negative slope |
| P19 | Pantheon+ residuals have more extreme outliers than a bell curve allows | Excess kurtosis of residual divided by stated error, against simulated Gaussian draws | Positive kurtosis |
| P21 | When two surveys measured the same supernova, the two answers agree much better than the published error table says they should | Chi-squared of the differences using the published stat+sys covariance | Chi-squared too low |
| D12 | Supernova colours differ between the ten DES fields | Between-field regression of colour, shuffled within redshift fifths | None (nine offsets). We also report whether the field pattern correlates with the open half |
| D14 | DES supernovae sit to the west of their host galaxies more often than to the east | Rayleigh test for a preferred compass direction, 0.3 to 10 arcseconds from the host | Mean direction within 45 degrees of west |
| X01 | For supernovae in both DES (Dovekie) and Pantheon+, the DES distance is larger by about 0.04 mag for nearby ones than for distant ones | Difference of mean gaps, shuffled labels | Nearby minus distant is positive |

Not locked: the other results with open p between 0.02 and 0.06 (P01, P08, P12, P22, P24, D07, D15). With 45 tests, about two of those would be expected by luck.

X05 (lensed quasars) has six objects and no hidden half, so it can't pass by our rules.

**Amendment, made before any hidden result existed.** The first launch crashed on P11 with no output, because at least one hidden supernova has zero spare data points (NDOF = 0), which makes the logarithm infinite. Such objects are now left out of P11. None occur in the open half, so the open result doesn't change.
