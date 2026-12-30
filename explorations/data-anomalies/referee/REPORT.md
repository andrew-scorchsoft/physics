# Referee's report on the anomaly search

26 December 2026. One AI agent that had no part in the search. No human specialist has checked any of this. "My code" means scripts in `scripts/` here, written without using the teams' code.

**Nothing here points to new physics.** The numbers are honest and repeatable. Two faults in widely used data deserve a closer look, and so does one typing slip. Three explanations offered by the teams are weaker than they said.

## Do the ledgers look complete?

Mostly. The teams report 362 tests, and I count 358 rows. The gap is the gravitational-wave team's four replaced statistics, which sit in a side column.

**362 is a minimum.** The galaxies ledger puts 17 flawed first runs on one line (`Wx`). That team's leftover scripts also took extra looks at the open half, and the high-energy and precision teams say they did too. A fair total is nearer 400, which changes no verdict.

## Was the hidden half really untouched?

I found no sign that it wasn't, but it can't be proved.

- **Galaxies:** some leftover scripts load all the data, which worried me. They were all written after the hidden run (13:51), from 13:52 on.
- **Expansion, galaxies and pulsars:** the lock file is older than the hidden result, by 10, 37 and 7 seconds.
- **Gravitational waves, high-energy sky and precision numbers:** the lock file was edited after the run to add results, so its date proves nothing. We have the teams' word.
- **No lock was pushed before the hidden run,** because teams were told not to use git. Next time, push each lock first.
- Pulsars and expansion each declared an early glimpse (published European values, and whole-sample fits). Neither looks harmful.

**Hiding half guards against luck, not faults.** Both halves share instruments, software and papers. That's why 8 of 8 galaxy claims passed. A pass there means "something is in the data", not "something is in the sky".

## Do the scripts run?

Yes. I reran every team's hidden-half script in a separate copy. All matched to the printed digits. For pulsars I reran only the claim that passed.

## Which survive correction for everyone's tests?

The teams corrected for their own tests. Here each hidden p is multiplied by the 31 claims locked by all teams, and by all 362 tests. The second is harsh.

| Claim | Hidden p | x 31 | x 362 |
| --- | --- | --- | --- |
| DES supernovae west of hosts | 5e-16 | 2e-14 | 2e-13 |
| Pantheon+ repeats agree too well | 2e-8 | 6e-7 | 7e-6 |
| Pantheon+ outliers | 0.0002 | 0.006 | 0.07 |
| Badly fitted supernovae look brighter | 0.0035 | 0.11 | 1 |
| Old Sloan redshifts, three claims * | 3e-5 or less | 0.001 or less | 0.01 or less |
| Cosmicflows-4 group slope | 0.017 | 0.51 | 1 |
| Weak rotation-curve wiggles (floor) | 0.001 | 0.03 | 0.36 |
| MaNGA outer stars bluer * | 5e-5 | 0.001 | 0.02 |
| Hydrogen-rich neighbours | 0.005 | 0.15 | 1 |
| Star-speed lean on the sky * | 1e-8 | 3e-7 | 4e-6 |
| Black hole mass ratio | 0.0046 | 0.14 | 1 |
| Auger array position | 0.018 | 0.56 | 1 |
| Partial-wave scatter * | 1e-4 | 0.003 | 0.04 |
| Guessed nuclear masses | 0.00015 | 0.005 | 0.05 |
| Particle results drift | 0.0005 | 0.015 | 0.18 |
| Pulsar mismatch, my corrected odds | 0.0007 | 0.02 | 0.25 |

\* My estimate from the size of the effect, because the team's shuffles stop at 1 in 2,000. "Floor" means the real odds could be longer.

## The numbers I recomputed

### 1. Cosmicflows-4: the arithmetic is right

- Listed distances follow the Sloan source ratio with **+4.98**, where the source paper's formula has -5 (34,045 galaxies, correlation 0.997). The southern 6dF ones give **-5.03**.
- **The best evidence doesn't rest on anyone's definition.** 45 galaxies are in both source surveys. Their ratios agree in sign (correlation +0.77). Yet Cosmicflows-4 adds one and subtracts the other, so one of them has to be wrong.
- The source looks the right way round: its ratio rises with a galaxy's size (+1.07), as it should. The listed distances then rise with size too (+5.1), when they should fall.
- The paper's own printed table follows the plus sign (nine groups, correlation 0.97). So this isn't a copying fault at VizieR.

**What doesn't back it up:**

- **The locked claim was a different fault** (own against group redshift), and it fails correction. The sign was found afterwards. It's an arithmetic match, so odds don't apply.
- **The motion test failed and has little power.** My code gives -0.38 +/- 0.17, close to the tester's -0.35 +/- 0.15. The tester said group redshifts would have passed, at -0.51 +/- 0.15. With the Sloan catalogue's own groups I get only **-0.23 +/- 0.21**, so that depends on whose groups you use.
- The source ratios, with their original sign, give +0.14 to +0.33, with errors of 0.24 to 0.32. A correct catalogue should give about +0.73. So this test can't settle either sign.
- Supernovae and spirals in the same groups lean the right way for a flip, but only by about 1 sigma.
- One published comparison found the opposite, and nobody has explained why.

**Verdict:** a likely bookkeeping fault, and worth a closer look. It's NUMERICAL, not proved. The original table or the authors would settle it. I found no correction notice.

### 2. Old Sloan redshifts: the offset is real, the cause isn't shown

Using medians, old minus young galaxies:

| Compared with old Sloan | My code | Team or tester |
| --- | --- | --- |
| MaNGA | +14.8 +/- 0.4 km/s | about +15 |
| DESI | +10.3 +/- 0.7 km/s | +11.1 +/- 0.7 |

- The DESI test passed, but **my median sits on the lower edge of its +10 to +20 range**. That range was wide, and the two surveys differ by over 5 combined errors.
- The predicted rise with star speed is missing in DESI (+10.9 falling to +7.7) but clear in MaNGA (+9 to +21). So one of the newer surveys probably has a smaller fault too.
- **It isn't two independent things explained by one cause.** The same Sloan redshifts are in both comparisons.

**Verdict:** worth a closer look as a data fault. Refitting some old Sloan spectra with other templates would test the cause.

### 3. Pulsars: weaker than stated

The locked odds treat all 40 numbers as separate. They aren't. Each pulsar's two sky-motion errors are linked, by up to 0.8. Allowing for that moves the hidden p from 0.0003 to **0.0007**. For two pulsars I couldn't work out the European link, so I left it out. The team's rounding check weakens it separately, to 0.002.

### 4. Precision numbers: the values hold

- I get the same values: 2.27, 0.613 and +0.101. The hidden partial-wave results come from 14 papers, so I resampled papers. The effect holds at 5 sigma.
- **Guessed masses: "errors 1.5 times too wide" is only half the story.** That describes the typical miss. The ordinary standard deviation is 0.99 in both halves, because a few guesses miss badly. So the stated errors are about right overall. The hidden half also leans on the 1995 table (0.41), while the 2003 table shows nothing (1.16).
- The table-makers' [2003 lecture](https://arxiv.org/abs/nucl-ex/0302020) (section 4.1) already says their guesses agreed with later measurements "in the great majority of cases".

### 5. Black hole masses: two or three ordinary bumps will do

I fitted bumps to the open half only, then compared the hidden half. Two bumps give 0.108 +/- 0.056 and three give 0.231 +/- 0.055. We saw 0.184. No repeating ratio is needed.

## Boring explanations the teams missed

- **Auger: part of the altitude story falls apart.** The team said the ratio of two energy measurements shows the fault is in the measuring. But four telescope sites make the second measurement, and the highest ground is mostly seen by one of them (site 4). Altitude alone gives -3.1 sigma. Allow for the site and it's **0.0 sigma** (-0.000 +/- 0.024 per 100 m). So differences between sites explain the ratio just as well. The main effect was never significant.
- **Auger again:** shifting every energy by a few per cent barely changes the average above a cut-off when numbers fall steeply with energy. "Reads 2 to 3% low" may not mean what it seems to. Counting showers would be a better test.
- **Rotation curves:** the method caught planted weak wiggles only 16% of the time, and telescope blur wasn't modelled. It can't tell physics from blur.

## Are the made-up comparison data right?

- **Good:** gravitational waves use the collaboration's own simulated detections. Supernova tests use the full error table. The neutrino team caught its own uneven live time.
- **Too simple:** burst times were compared with a steady clock, not the detector's real live time. The motion test's scrambled data gave errors of 0.08 to 0.09, where the real one was 0.146. The pulsar odds are covered above.
- **Not in dispute:** the galaxies team's small odds are real, but mostly measure calibration.
- One lock was wrong (gamma-ray burst direction). The team said so and didn't rerun it, which was right.

## The Particle Data Group slip

Confirmed. The 2026 database stores ADACHI 2025Z for B0 to K*(892)0 gamma as 0.00414 and uses it in the average. The [Belle II abstract](https://arxiv.org/abs/2411.10127) says 4.14 x 10^-5, and so does PDG's own footnote. Andrew reported it on 26 December 2026. On 30 December PDG confirmed the error and cause and reported correcting the database entry, average and fit. See [M01](../../../OUTBOX.md#m01) and the [data note](../precision-numbers/README.md).

## Did one cause explain two unrelated things?

No. The matcher tried 38 explanations and kept two. One failed its test. The other passed, but both comparisons share the same suspect data. By our own rule 5, nothing passes.

## What I didn't do

- I didn't recompute the supernova-fit, supernova-outlier, MaNGA, rotation-curve, hydrogen or star-speed claims with my own code. I only reran the teams' scripts.
- I didn't run git, so I can't say what was committed when. I judged the order from file dates, which can be changed.
- I didn't check the conformal gravity result (T13-41). It still needs a referee.
- My check on earlier work was six web searches and the papers named here. That's short.
- I made one mistake on the way: my first precision script forgot to sort by year and found almost no data. It's fixed.

## Run it again

Set the folders named at the top of each script to the teams' downloads, then run with `python3 -I`. They need NumPy, SciPy and pandas, and take seconds each.

| Script | Checks |
| --- | --- |
| `cf4_sign.py`, `printed_table.py`, `flow_own.py` | Cosmicflows-4 |
| `old_redshifts.py` | Old Sloan redshifts |
| `pulsar_errors.py` | Linked pulsar errors |
| `precision_own.py` | Particle and nuclear claims |
| `gw_own.py` | Black hole masses |
| `small_checks.py`, `auger_eyes.py` | DES positions, Pantheon+ repeats, Auger |

Data sources, versions and terms are in each team's `SOURCES.md`. I fetched only one new file, the 2003 lecture (Audi, arXiv:nucl-ex/0302020), on 26 December 2026.
