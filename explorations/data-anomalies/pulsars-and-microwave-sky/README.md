# Pulsars and the microwave sky

**Short answer: no sign of new physics.** We ran 49 tests on pulsar timing data and on maps and spectra of the microwave sky. We locked four odd results and checked each once on data we had kept hidden. Three failed. One passed: two teams timing the same pulsars disagree about distances and motions a bit more than their error bars allow. The likely cause is ordinary and partly published already: error bars that are slightly too small.

Evidence label: NUMERICAL. The cause we suggest is a CONJECTURE, apart from one pulsar where it is KNOWN.

## The one that survived

Pulsars are dead stars that tick like clocks. Two teams, NANOGrav in North America and the European Pulsar Timing Array (EPTA), time many of the same ones with different telescopes. Each publishes a distance (as a parallax, the tiny yearly wobble in a star's position) and a drift across the sky.

If the error bars were right, the typical gap between the teams would be 1 on our scale. It isn't.

| Pulsars | Numbers compared | Typical gap, in error bars | Chance of this if error bars are right |
| --- | --- | --- | --- |
| Open half (7 pulsars) | 19 | 1.31 | 0.028 |
| **Hidden half (14 pulsars), one locked run** | **40** | **1.40** | **0.0003** |

Correcting for the four locked tests gives 0.0013. Correcting for all 49 gives 0.015.

### What we tried to blame

| Dull explanation | What happened |
| --- | --- |
| The European table rounds its errors to one digit | Taking the worst possible rounding, the hidden half gives 0.002. Multiplied by all 49 tests that is 0.10, so **the corrected result is then no longer convincing** |
| One bad pulsar | Dropping J1455-3330, the biggest gap, leaves 0.0017. Dropping it and using worst-case rounding leaves 0.008 |
| NANOGrav's choice of analysis | Its second ("wideband") analysis shows the same thing: a typical gap of 1.30 over both halves |
| The solar wind, which hits pulsars near the Sun's path hardest | No. The gap is the same size near that path (1.38) and away from it (1.36) |
| Slow, unexplained drifts in the pulsar's ticking | Partly. The gap is 1.57 where NANOGrav models such drifts and 1.21 where it doesn't |
| Different treatment of thin gas between us and the pulsar | Likely for at least one pulsar. We can't test the rest without refitting the raw data |

### Is it known?

Mostly, yes.

- For J1455-3330, our biggest gap, [Lam and co-workers](https://arxiv.org/abs/2506.03597) show that NANOGrav's flexible gas model absorbs the parallax signal. A simpler gas model brings it to within about two error bars of the European value.
- [Deller and co-workers (2016)](https://arxiv.org/abs/1604.02367) used radio imaging to show that several pulsar timing distances and motions were wrong by up to five error bars.
- The [Australian team's comparison](https://arxiv.org/abs/2107.04609) also lists mismatches, including J1713+0747, J1022+1001 and J1730-2304.
- The [European paper](https://arxiv.org/abs/2306.16224) says its parallaxes agree with NANOGrav's earlier 12.5-year release.

We didn't find a paper that adds up the mismatch for these two newer releases as we did. That doesn't make it new.

**In fairness:** a typical gap of 1.4 is modest. Neither team claims its errors cover every choice of gas model. NANOGrav's errors come from a fit with the noise levels held fixed, while the European ones allow the noise to vary.

### Where else it should show up

If the gas model is to blame, the same cause makes predictions that we have **not** tested. Someone else should.

1. Compare NANOGrav's 15-year values with MeerKAT's or the third Australian release. The typical gap should again be 1.2 to 1.6 error bars.
2. NANOGrav's parallaxes should come out low. After opening the hidden half we noticed they average 0.057 ± 0.014 thousandths of an arcsecond below the European ones. The error bars are too small, so treat that as under three sigma, and as a hint only.
3. Refitting NANOGrav's data with a smooth gas model should move its parallaxes towards the European values.

While reading the literature we saw three outside values, so leave those pulsars out: MeerKAT's J1455-3330, which agrees with the idea, and Australia's J1713+0747 and J1730-2304. J1713+0747 goes against prediction 2, because the older Australian value is lower than NANOGrav's.

**What would change our mind:** a gap that stays after both datasets are refitted with the same gas and noise models.

## The three that failed

| Claim | Open half | Hidden half |
| --- | --- | --- |
| ACT sees a bigger polarisation twist at 150 GHz than at 90 GHz | 0.31 degrees, p = 0.014 | 0.09 degrees, p = 0.33 |
| Pulsar residuals scatter more further from the Sun | correlation 0.042, p = 0.0075 | 0.021, p = 0.086 |
| WMAP's temperature swings are smaller than Planck's | -0.99%, p = 0.017 | +0.74%, p = 0.13 |

## What we didn't find, and how small it could have been

The timing limits come from planting fake signals in scrambled residuals. A real signal would be partly soaked up by the timing fit, so the true limits are weaker.

| We looked for | Result | We would have caught |
| --- | --- | --- |
| Pulsars at one telescope running late together | Nothing (p = 0.51) | 30 billionths of a second half the time, 50 every time |
| A shared wobble that depends on direction | Nothing (p = 0.73) | 70 billionths of a second |
| A pull towards the Moon | Nothing (p = 0.95) | 10 billionths of a second |
| A pattern three times a year | Nothing (p = 0.39) | 20 billionths of a second |
| Day of the week | Nothing (p = 0.95) | 35 billionths of a second on one weekday |
| Time running differently backwards, in ticking, gas or brightness | Nothing (p = 0.92, 0.41, 0.38) | Not measured |
| Temperature slopes lining up with the Solar System | Nothing (p = 0.19) | A 10% stretch every time, 5% three times in four |
| Left or right handedness in the temperature map | Nothing (p = 0.62) | Not measured |
| Even, odd, prime or repeating multipoles | Nothing (p = 0.25 to 0.91) | Not measured |

WMAP and Planck agree well at angles under about 4 degrees. Temperature swings match to about 0.1% in WMAP's V band, open half only. At bigger angles they differ by 0.6% to 5%, which we put down to different ways of removing our own Galaxy.

## How we did it

- **Reading the data correctly:** we reproduced NANOGrav's published residual scatter to three decimals for 32 of 34 open pulsars. The paper's table differs from the v2.1.0 files for the other two. J2214+3000 is 0.407 in the table and 0.436 in the files. J0645+5158 is listed with 17,670 arrival times and a scatter of 1.592 microseconds; the files have 10,403 and 0.159. We compared the arXiv version of the table, and didn't chase the reason.
- **Split:** seed 20261226. Pulsars were split 34 and 34 by name, sky maps into 96 and 96 patches, and spectra into 100-wide blocks of multipoles, one from each neighbouring pair. `python scripts/reproduce.py` prints the pulsar lists.
- **False alarms:** 16 timing tests on scrambled data gave p < 0.05 4.5% of the time. Eight map tests take their odds straight from 1,000 simulated skies, so they are right by construction if the simulations are.
- **Every test is in [TESTS.csv](TESTS.csv).** Seven of 49 were under 0.05 in the open half. Three of those seven were our own mistakes or known quirks: P25 used the wrong European files, M14 had a noise model that was too simple, and P24 came from imperfect pulse templates. M13 shares M14's fault.
- **Reruns:** we first ran the WMAP tests with approximate telescope beams, which gave a false 2.9% mismatch. We fixed that before locking anything, and reran M09, M10, M11, M13 and M14.
- **The locked claims** are in [LOCKED.md](LOCKED.md), unchanged since before the hidden run.

## Weak points

- The two halves of the sky map come from one sky, so patterns bigger than a patch (15 degrees) cross the split.
- NANOGrav's and Europe's results share the same pulsars. Real slow drifts would affect both, which would make them agree more, not less.
- We used finished results, not raw arrival times.

## Run it again

About 1.4 GB, and a few minutes. Needs Python with NumPy, SciPy, healpy and Astropy.

```
sh scripts/fetch.sh data
export DATA="$PWD/data" OMP_NUM_THREADS=1
cd scripts
python reproduce.py
python pulsar_tests.py open
python sky_tests.py prepare
python sky_tests.py open
python checks.py
python sensitivity.py
python pulsar_tests.py hidden P27 P11
python sky_tests.py hidden S06 M09
python attack.py
```

Data sources and terms are in [SOURCES.md](SOURCES.md).
