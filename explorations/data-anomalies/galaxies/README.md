# Galaxies team: what the data showed

**No sign of new physics. We found what looks like a serious mistake in a widely used list of galaxy distances, and a redshift error in the older Sloan survey that depends on the type of galaxy.** Both need checking by someone else before anyone quotes them.

We ran 97 tests on half the data (plus four flawed first versions), locked eight claims, then looked at the hidden half once. All eight passed. That sounds impressive, but they passed because most are faults or known effects shared by both halves. Hiding half the data guards against luck. It can't guard against a miscalibrated instrument.

## The two finds worth following up

### 1. About 34,000 distances in Cosmicflows-4 appear to be flipped (NUMERICAL)

Cosmicflows-4 is the standard list of 55,877 galaxy distances. Most of its northern distances come from a Sloan catalogue (Howlett and others, 2022), which gives a ratio for each galaxy: the distance its redshift suggests, divided by its true distance. If the ratio is above one, the galaxy is nearer than its redshift suggests.

In the copy of Cosmicflows-4 served by VizieR, those galaxies are placed farther away instead.

| Check | Should be | Sloan galaxies | 6dF galaxies (south) |
|---|---|---|---|
| Change in distance modulus per unit of the log ratio | -5 | **+4.98** (34,045 galaxies, scatter 0.012 mag) | -5.03 (7,111 galaxies) |
| Same, in the published group table | -5 | **+4.99** (15,834 groups) | not checked |
| Change per unit of log apparent size, from raw Sloan pictures | about -5 | **+4.98** (31,711 galaxies) | not checked |
| Agreement with distances to spirals nearby in space | positive | -0.09 +- 0.05 | +0.32 +- 0.08 |

The third row doesn't use the Sloan distance catalogue at all. At a given redshift, star speed and surface brightness, a galaxy that looks bigger must be closer. In this table it's farther.

There is a second, smaller fault. The Sloan ratios were worked out from each group's average redshift, but turned into distances using each galaxy's own. This is what our locked claim caught: inside rich groups, northern distances follow each galaxy's own redshift (slope 0.71 +- 0.09) and southern ones don't (0.06 +- 0.10). The hidden half agreed: north minus south was +0.40 +- 0.17, p = 0.017. The flipped sign turned up while we were explaining that, using all the data, so it wasn't itself a locked claim. It doesn't rest on odds, though: it's a near-exact match across 34,000 rows.

**In fairness.** We couldn't reach the authors' own database, so the fault could have entered at VizieR rather than in the original. The 2023 paper describes the Sloan step in words and doesn't print the formula. We found no correction notice, and a [2026 study](https://arxiv.org/abs/2608.14265) co-written by the catalogue's lead author still uses the Sloan part without mentioning this, though not finding a notice doesn't prove there isn't one. **What would change our mind:** the original table showing the opposite sign, or a different meaning for the ratio.

**Why it matters if right.** Galaxy motions come from these distances, so the Sloan part would have its motions reversed. That affects published work on large-scale flows.

### 2. Older Sloan redshifts read low for old galaxies (NUMERICAL)

Galaxies full of old stars have catalogue redshifts too low by about 15 km/s. Young, star-forming ones are fine. The quoted error is about 4 km/s.

| Galaxies | New MaNGA star redshift minus old one |
|---|---|
| Young stars (D4000 below 1.4) | -0.3 +- 0.3 km/s |
| Middling (1.6 to 1.8) | +5.2 +- 0.3 |
| Old stars (1.9 to 2.1) | +14.5 +- 0.3 |
| No gas glow, fastest stars (over 250 km/s) | +21.4 +- 0.6 |

Radio telescopes act as a referee, because hydrogen speeds don't depend on starlight. They side with the new values.

| Radio check | Old redshift | New redshift |
|---|---|---|
| Trend with colour, open half | r = +0.16, p = 0.0005 | r = +0.02, p = 0.66 |
| Trend with colour, hidden half | r = +0.17, p = 0.0005 | r = +0.00, p = 0.95 |
| Offset for old-star galaxies | +13.4 +- 2.3 km/s | +4.1 +- 1.4 km/s |

A separate radio survey (ALFALFA, 2,799 hidden-half galaxies) gives the same trend: r = +0.18, with a chance of roughly one in 10^20.

**Ordinary explanation.** Almost certainly the model spectra the Sloan software compares each galaxy with. The shift follows the age of the stars, and hardly changes with redshift or the date of the spectrum. One caution: the radio check has only 65 old-star galaxies, because few of them hold hydrogen.

**Already known?** Partly. [Maddox and others (2013)](https://arxiv.org/abs/1305.6154) saw that red galaxies sit off-centre when radio and Sloan speeds are compared, and mention an unexplained 7.3 km/s offset in the earlier data release. [Sadeh and others (2015)](https://arxiv.org/abs/1410.5262) suspected the template fitting of causing a bias of a few km/s. We didn't find this trend with stellar age measured before.

**Why it matters.** Searches for gravity's effect on light in galaxy clusters look for a shift of about 10 km/s between the central galaxy and the rest. Central galaxies have old, fast stars, so this error is the same size as the signal and would tend to hide it. We haven't checked which studies used the affected redshifts.

## Survived, but known or ordinary

| Locked claim | Hidden half | Verdict |
|---|---|---|
| Bumps in galaxy rotation curves (SPARC) are weaker than the usual acceleration rule predicts from visible matter | Strength 0.38 against 1.00 +- 0.09, p = 0.001 | Known in substance: [Ko and others (2025)](https://arxiv.org/abs/2508.03569) found features match less well than expected. A perfectly smooth dark halo would give about 0.59, so that covers part of the gap. Blurring by the telescope and errors in the starlight maps could cover the rest. We haven't modelled either. Dropping the inner galaxy doesn't remove it |
| In MaNGA, outer stars read about 1.4 km/s bluer than the centre, more so in tilted galaxies | r = -0.085, p = 0.0005 | Known fault. [Zhu and others (2019)](https://arxiv.org/abs/1901.05616) got a similar signal from the same software and called it "likely a spurious signal" |
| Hydrogen-rich neighbours share line width at a given hydrogen mass | +0.049 against +0.004 +- 0.015, p = 0.005 | Weak. Doesn't survive correction for all our tests. Shared distance errors push the same way |
| Star speeds in elliptical galaxies lean towards one side of the sky | 0.0037 dex against 0.0009, p = 0.0005 | Halves and changes direction when colour is left out, which points to small colour errors across the Sloan pictures |

## Clean blanks

These came back empty on the open half, with sizes we'd have been likely to notice.

- **Pairs of stars don't prefer to circle one way.** Among 18,034 wide pairs the excess is +0.2% +- 0.8%. A planted 3% excess was caught 98% of the time. No preference with or against the Milky Way's turning either (-1.3% +- 0.8%).
- **Wide pairs aren't drifting apart more than together** (-1.1% +- 1.1%, 8,746 pairs), and don't line up with the Milky Way's plane (0.005 +- 0.007).
- **No drift in orbital speed with separation** in our simple test of 9,787 pairs (r = -0.002 +- 0.01). The typical value does rise from 0.55 to 0.61 beyond 10,000 AU. That's the region other teams argue about, and hidden third stars can cause it, so we don't settle anything.
- **Rotation speed doesn't depend on which way a galaxy points on the sky** (0.5%, where chance gives 0.8%; 1,887 galaxies).
- **No regular steps in redshift** between 340,438 close pairs, tested from 30 to 150 km/s (p = 0.06).
- **SPARC galaxies don't break the usual gravity rule by direction, tilt, size or publication year.** With 68 usable galaxies only large effects would show.

## How far to trust this

- 41 of 97 open-half tests gave p below 0.05, far more than chance. Most are instrument effects or ordinary galaxy behaviour. A small p here means "something is there", not "something is new".
- The brief suggested 15 to 40 tests. We ran more, and corrected for 101.
- The smallest p our shuffles can give is 0.0005 (0.00025 in places), which becomes 0.05 after correction. Where we quote stronger odds, they come from the size of the correlation.
- Halves share instruments and calibration. Some galaxies appear in two surveys, so the Sloan checks aren't fully independent.
- We caught four mistakes of our own, listed in `TESTS.csv`. The worst read missing star speeds as 1e20.
- Checks after the hidden run used all the data. They explain claims and aren't fresh tests.

**Reading the data correctly.** With the cuts of McGaugh, Lelli and Schombert (2016) we get 2,696 points (they have 2,693), an acceleration scale of 1.16e-10 m/s^2 (they have 1.20 +- 0.02) and scatter of 0.13 dex (the same). We keep 147 galaxies to their 153.

**Method check** (`results/plants.csv`). Scrambled data gave false alarms 2% to 8% of the time, against the 5% expected. Planted signals of 1 km/s per step, a 3% circling excess and a slope of 0.5 were caught 96% to 100% of the time. The rotation-curve test is weak and caught its plant only 16% of the time.

## What to check next

1. **Get the original Cosmicflows-4 table** and test the sign. If it's flipped there too, tell the authors before anyone builds on it.
2. **A prediction for the redshift error:** the DESI survey used different software, so DESI minus old Sloan redshifts should be near zero for young galaxies and about +15 km/s for old ones.

## Files

- `TESTS.csv`: every test, with hidden-half results.
- `LOCKED.md`: the eight claims, written first.
- `SOURCES.md`: where the data came from.
- `results/`: hidden-half run, planted signals, follow-up checks, the SPARC split.
- `scripts/`: set `GALDATA` to a download folder, run `fetch.sh`, then `python3 sparc.py open` and so on. `hidden.py` refuses to run twice. `attack.py` makes the follow-up checks.
