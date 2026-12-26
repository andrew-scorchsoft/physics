# Claims locked before opening the hidden half

Written 26 December 2026, after 97 tests on the open half (plus four earlier flawed versions, also listed in TESTS.csv) and before any script was run on the hidden half (one published-number check on SPARC used all galaxies, but tests no claim here). Each claim is run once by `scripts/hidden.py`, which refuses to run twice. A claim passes if the hidden half gives the same sign and p below 0.05. We're testing eight, so chance alone would pass about 0.4 of them.

Half membership comes from a hash of an identifier with the salt `galaxies-20261226` (see `common.is_open`), so nobody can choose it: SPARC by galaxy name, MaNGA and SDSS by plate, ALFALFA and Gaia by 10-degree sky cell, Cosmicflows-4 by group, SLACS by lens.

| No. | Test | Exact claim | Statistic | Open half |
|---|---|---|---|---|
| 1 | H1 | The SDSS catalogue redshift reads too low, compared with the radio redshift of the same galaxy, by more in redder galaxies | Rank correlation of (ALFALFA cz minus SDSS cz) with colour corrected for redshift, positive; colours shuffled | r = +0.16, p = 0.0005, n = 2,977 |
| 2 | M17 | The new MaNGA star redshift minus the older catalogue redshift rises with galaxy mass | Rank correlation with mass, positive; masses shuffled | r = +0.35, p = 0.0005, n = 4,099 |
| 3 | M19 | The Green Bank and Arecibo radio redshifts in the MaNGA follow-up side against the older redshift: radio minus old rises with colour | Rank correlation with g-r, positive. M20 (radio minus new) is run beside it and should show nothing; it isn't a claim | r = +0.16, p = 0.0005, n = 555 |
| 4 | C7 | In rich Cosmicflows-4 groups, elliptical-galaxy distances follow each galaxy's own redshift in the north (SDSS) but not in the south (6dF) | North slope minus south slope, positive; groups resampled | +0.65 +- 0.13, p = 0.0005 |
| 5 | S15 | Wiggles in SPARC rotation curves are weaker than the usual acceleration rule predicts from the visible matter | Strength below simulated strength; 1,000 simulated samples with the quoted errors | 0.43 against 0.99 +- 0.19, p = 0.006, n = 46 |
| 6 | M6b | In MaNGA the outer stars read bluer than the centre, by more in tilted galaxies | Rank correlation of (outer minus centre star speed) with tilt, negative; tilts shuffled | r = -0.11, p = 0.0005, n = 2,442 |
| 7 | A4c | ALFALFA neighbours within 1.5 Mpc share line width at fixed hydrogen mass | Mean product of leftovers above the shuffled value, positive; shuffled within distance slices | +0.062 against +0.010 +- 0.011, p = 0.001 |
| 8 | G8c | The random star speed of early-type galaxies, at fixed light, size, colour and dust, has a sky dipole | Dipole size; plates shuffled. Direction must also be within 60 degrees of the open one (RA 222, Dec -49) | 0.0058 dex against 0.0009, p = 0.0005 |

What we expect before looking: 1, 2 and 3 are one cause, a redshift error in the older SDSS spectra that depends on galaxy type. 4 looks like bookkeeping in how distances were worked out. 5 to 8 probably have ordinary explanations. None looks like new physics.

Power note added after the planted-signal runs, still before the hidden run: the S15 method is weak (it catches 0.4-strength fake wiggles only 16% of the time), so a hidden-half miss for claim 5 would mean little.
