# Claims locked before opening the hidden half

Written on 26 December 2026, after the open half and the planted-signal checks, and before any of these tests touched the hidden half. Each gets one run, with the same code. A claim passes if the script's two-sided p-value is under 0.05 **and** the sign matches.

We chose the four open-half results that were smallest after throwing out tests we knew were badly built (see `TESTS.csv`). With 49 tests, two or three results under 0.05 are expected by luck, so these are weak candidates to start with.

| Test | Exact claim | Open half | Our guess at a dull cause, written first |
| --- | --- | --- | --- |
| P27 | NANOGrav 15-year and European (EPTA DR2) published distances and sky motions for the same pulsars differ by more than their quoted errors. Statistic: sum of squared pulls against chi-squared | 32.4 for 19 numbers, p = 0.028 | One or both teams' errors are slightly too small, because they model gas and slow drifts differently |
| S06 | The polarisation twist measured from ACT's EB spectrum is larger at 150 GHz than at 90 GHz. Statistic: difference over combined error, multipoles under 2,500, 20-wide bins | 0.278 ± 0.078 against -0.033 ± 0.100 degrees, p = 0.014 | Detector angles are known no better than about 0.1 degree, and differ from array to array |
| P11 | Whitened NANOGrav residuals scatter slightly more when the pulsar is further from the Sun. Statistic: rank correlation, shuffled within each pulsar | +0.042, p = 0.0075 | Near the Sun, NANOGrav fits the gas column in shorter windows, which soaks up more noise |
| M09 | WMAP's V-band map shows smaller temperature swings than Planck's SMICA map at 1 degree. Statistic: slope of (WMAP - Planck) on Planck, sign-flipped by patch | -0.99 ± 0.42 per cent, p = 0.017 | Different cleaning of our own Galaxy. In the open half the gap is only at angles over about 4 degrees |

Commands: `python pulsar_tests.py hidden P27 P11` and `python sky_tests.py hidden S06 M09`.

One disclosure: while copying the European table, we saw the European published values for hidden-half pulsars. We hadn't compared them with NANOGrav's.

