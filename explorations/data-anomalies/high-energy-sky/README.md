# The high-energy sky: did anything not fit?

**No. We ran 41 tests on cosmic rays, fast radio bursts, gamma-ray sources, gamma-ray bursts and neutrinos, and found nothing that needs new physics.** Four leads went to the hidden half of the data. One passed, at p = 0.018. It isn't significant once you count the four tries, and it lines up with the slope of the ground under the detector.

Status: NUMERICAL. Run on 26 December 2026.

## What we did

1. We checked we were reading the files correctly (below).
2. We split every dataset by a fixed rule and hid half.
3. We ran 40 tests on the open half, plus one follow-up check. All are in [TESTS.csv](TESTS.csv).
4. We wrote down four exact claims in [LOCKED.md](LOCKED.md), then opened the hidden half once.

With 41 tests, a single one needs p below about 0.0012 to stand out. Two should fall below 0.05 by luck. Three did.

## Are we reading the data correctly?

| Check | We get | Published |
|---|---|---|
| Auger energy scale, E = A x S38^B | A = 0.197 ± 0.009, B = 1.014 ± 0.013 | 0.186, 1.031 |
| Auger showers | 81,121 | 81,121 |
| CHIME bursts, repeating sources | 4,539 and 83 | 4,539 and 83 |
| IceCube events | 1,134,450 | 1,134,450 |

The Auger fit uses only the public tenth of the data. It agrees within about 1.3 of its own error bars.

## The four leads

**Blazars near the Sun's path look more variable (p = 0.003 in the open half). FALSE.** This looked excellent. The best-fitting axis in the whole sky was within 5 degrees of the pole of the Earth's orbit, and Moon contamination of Fermi light curves is a [known effect](https://arxiv.org/abs/1302.5141). In the hidden half the correlation was -0.0001. This is what the hidden half is for.

**Shower energy depends on where in the array the shower lands. Passed, then explained.** See below.

**Radio burst dispersions come in steps of 187.5. FALSE.** This was [claimed in 2015](https://arxiv.org/abs/1503.05245) from 11 bursts. Neither half shows a significant effect, and the hidden half leans the other way. The same paper said bursts favour whole clock seconds. We see no sign of that in 1,663 bursts either (p = 0.64).

**Gamma-ray bursts last longer on one side of the sky. Not properly tested.** We locked the wrong direction because of an arithmetic slip, and it failed. The rule is one try, so we left it. [LOCKED.md](LOCKED.md) has the details. The original hint was weak (p = 0.078).

## The one that passed

Showers landing towards the east-south-east of the Auger array have slightly higher energies than those landing opposite. The size is 1.7% in the open half and 1.4% in the hidden half.

**Odds:** hidden half p = 0.018. Corrected for four locks, 0.074. Corrected for all 41 tests, 0.76. So it was never a discovery.

**What it probably is:** the ground slopes. Exploratory checks on both halves together ([ATTACK.txt](ATTACK.txt)):

- We locked a direction of -24 degrees from east. The ground runs downhill at -23 degrees. Auger's own paper gives [-30 degrees](https://arxiv.org/abs/2008.06486).
- Take out the trend with altitude and the effect drops from 3.3 sigma to 0.3 sigma.
- The highest quarter of the array, above about 1,430 m, reads 2 to 3% low. The rest is level.
- It is strong in steep showers (4.5 sigma) and absent in slanted ones (0.1 sigma).
- It fades as the energy cut is raised and is gone above 8 EeV.
- It also shows in the ratio of two energy measurements of the same showers (3.7 sigma, 383 showers). So it is in the measuring, not in the cosmic rays.

**What's left:** altitude and east-west position nearly move together (correlation -0.89), so we can't prove altitude is the cause rather than something else about that side of the array. The link to altitude is a CONJECTURE. We didn't find this small effect discussed in the two Auger papers we opened, but we only searched them by keyword. Two web searches turned up nothing either, which doesn't make it new.

**Where else it should show up:** if altitude is the cause, Auger's very slanted showers (60 to 80 degrees) should show no such effect, and the full Auger dataset should show it about three times as clearly. We haven't looked. Someone else should.

## A trap we fell into

Northern neutrinos seemed to follow the time of day (p < 0.001). Southern events, mostly ordinary cosmic-ray muons, do the same at nearly the same hour. The detector simply isn't on equally at all hours. We had assumed it was. With the southern events as a clock, nothing is left (p = 0.87).

## What we would have seen

These are the smallest effects that would clear the bar after counting all 41 tests. To catch one nine times in ten you need roughly a third more.

| Question | Smallest visible effect | What we saw |
|---|---|---|
| Lopsided cosmic rays, 2.5 to 8 EeV | 5.3% | 2.7% |
| Lopsided cosmic rays above 8 EeV | 15% (so the known 5 to 6% effect is out of reach) | 6.3% |
| Lopsided northern neutrinos above 3 TeV | 3.4% | 1.1% |
| Radio bursts following the solar day | 13% | 7.0% |
| Gamma-ray bursts following the solar day | 11% | 5.2% |

Other clean blanks: no day-of-week or Moon effect in cosmic rays, no lunar tide in the low-energy particle rate, no repeating gamma-ray bursts, no shared sky pattern between two burst detectors, no shared flaring of neighbouring blazars, no pull of neutrinos towards unidentified gamma-ray sources, and no shared busy days between IceCube, Fermi and Auger.

## Does the method work?

[PLANTED.csv](PLANTED.csv) has 11 tests with fake signals added. All 11 caught theirs every time at p under 0.05, and 8 of 11 after correction. Of the three that missed, C01 and G04 had their fake signal pointing against a random lean already in the data, and N04 used too few shuffles to ever reach the bar. On scrambled data, 8 false alarms came up in 132 tries, where 6.6 are expected. The array-position test was checked separately: it caught a planted 2% effect in 33 of 40 tries, and gave 4 false alarms in 40.

**Weak spots.** Not every test had a signal planted. Radio burst and gamma-ray burst times were compared with uniform time, not a measured live-time record. Several tests share data, so they aren't fully independent. The extra looks made while chasing leads aren't in the count of 41.

## Files

- [TESTS.csv](TESTS.csv): every test. [LOCKED.md](LOCKED.md): claims, results and our mistake. [HIDDEN.csv](HIDDEN.csv): the one hidden run.
- [PLANTED.csv](PLANTED.csv), [ATTACK.txt](ATTACK.txt): checks. [SOURCES.md](SOURCES.md): data, versions and terms.
- `scripts/`: set `HES_DATA`, then run `reproduce.py`, `tests.py open`, `plant.py`, `locked.py` and `attack_position.py`.
