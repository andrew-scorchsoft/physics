# Expansion data: does anything not fit?

**No sign of new physics.** We ran 45 tests on supernovae, galaxy distances, galaxy ages and lensed quasars. Six patterns were strong enough to lock. Four passed on the hidden half. All four look like quirks of how the data was made, not of the universe. Two have a clear cause, one is already in the literature and one is still open.

This is AI work that no outside specialist has checked.

## What passed

A supernova's "residual" is how much brighter or fainter it looks than the standard expansion model says. A millimagnitude (mmag) is about 0.1% in brightness.

| Pattern | Open half | Hidden half | Hidden p | p × 45 tests | Where it comes from |
| --- | --- | --- | --- | --- | --- |
| **D14. DES supernovae sit west of their host galaxies** | Direction strength 0.22 | 0.24 | 5 × 10⁻¹⁶ | 2 × 10⁻¹⁴ | Stated positions are off by up to an arcsecond on some camera chips |
| **P21. Two looks at one supernova agree too well** (Pantheon+) | Chi-squared 10.8 for 53 pairs | 19.2 for 64 | 2 × 10⁻⁸ | 9 × 10⁻⁷ | The error table leaves out something both looks share |
| **P19. Too many extreme outliers** (Pantheon+) | Kurtosis +0.91 | +0.94 | 0.0002 | 0.01 | Known. Not seen in DES |
| **P11. Supernovae whose light curves fit the template badly look brighter** (Pantheon+) | −19 ± 7 mmag per standard deviation | −21 ± 6 | 0.0035 | **0.16** | Not settled |

By our strictest count **P11 doesn't pass**. Its hidden result is good, but 0.16 after correcting for 45 tests isn't convincing alone. If you only count the six locked claims it's 0.02.

Two failed. Colour differences between DES fields (D12) didn't repeat (p = 0.16). The 0.04 mag gap between the DES and Pantheon+ catalogues (X01) came out at 25 ± 13 mmag with p = 0.06, just short. That gap was [already reported](https://arxiv.org/abs/2408.07175) and [mostly explained](https://arxiv.org/abs/2501.06664) for the previous DES release.

[LOCKED.md](LOCKED.md) has the exact claims and [HIDDEN.csv](HIDDEN.csv) the results.

## What's behind each one

### D14: positions, not supernovae (NUMERICAL)

- It isn't just supernovae. All 17,316 other DES transients show it too: a median of 0.13 arcseconds west, plus or minus 0.003.
- It comes in blocks. The same camera chip in the same season is off by the same amount, up to 0.96 arcseconds. It gets worse from season 1 (0.11) to season 5 (0.31).
- We looked up 175 host galaxies in Pan-STARRS, an independent survey. In the shifted blocks the **hosts are about right** east to west (0.08 arcseconds off) and the **transients are wrong** (0.84 off). Both also sit about 0.2 arcseconds north of Pan-STARRS or more, which we haven't explained.
- The likely reason is published. [Kessler et al. 2015](https://arxiv.org/abs/1507.05137) (section 3.2.1) say the discovery pipeline used a star catalogue with a 250 milliarcsecond absolute precision, and that "a few percent" of chips still failed badly before a final fix.
- We found no sign that it affects distances: +13 ± 77 mmag per arcsecond, from 207 supernovae.
- **In fairness:** the light-curve pipeline fits its own position for each supernova, so the brightness measurements shouldn't care. We didn't find this shift described anywhere, but that doesn't make it new. It matters if you use the release's RA, DEC or host separation for work on where supernovae sit inside galaxies.

### P21: an error table that doesn't match its paper (NUMERICAL)

- When several surveys saw the same supernova, Pantheon+ keeps each measurement and links them in its error table. [Equation 5 of Brout et al. 2022](https://arxiv.org/abs/2202.04077) says the link should include the supernova's own motion through space, which is the same for every survey.
- In the released table that part seems to be missing. The link is typically 1.05 times the intrinsic-scatter part alone. In 46% of 138 pairs it's smaller than the motion part by itself. Seven pairs, from five supernovae, have no link at all.
- Light-curve noise alone explains the differences well (ratio 0.93).
- **It hardly matters.** Our rough repair moves the matter density from 0.332 to 0.335, a sixth of its error, and widens the nearby zero point from 7.1 to 7.2 mmag. Our repair is approximate, and isn't a replacement table.
- **Someone got there first.** [Wentao Li](https://skydex.org/pantheon-plus-repeat-variance) posted the too-good agreement on 22 December 2026, four days before us, and says it's in tension with Equation 5. We found it after our hidden test. The Pantheon+ and DES teams' own [combined analysis](https://arxiv.org/abs/2609.05053) says it first inherited these links and has since replaced them.

### P19: heavy tails, already known (KNOWN)

- [Dainotti et al.](https://arxiv.org/abs/2303.06974) found Pantheon+ follows a heavier-tailed curve than the usual bell. [Keeley et al.](https://arxiv.org/abs/2212.07917) looked and found nothing (kurtosis 0.04).
- We think we can see why they differ. Keeley's method mixes many supernovae together before measuring the tails, which blurs outliers away. Do it that way and we get 0.02. Keep each supernova separate and we get 0.91.
- About half goes away once each survey and distance range is scaled to its own spread, so uneven error bars explain part of it.
- The DES 5-year sample doesn't show it (+0.14, where ± 0.13 is expected by chance). That argues against a property of supernovae in general.

### P11: poor fits look brighter (NUMERICAL, not settled)

- It shows up in SDSS, SNLS, DES, Pan-STARRS and the older nearby surveys. It doesn't in Foundation (+13 ± 12).
- In the DES 5-year data, the 243 supernovae confirmed with a spectrum show it (−32 ± 9). The 1,279 identified from light curves alone don't (+2 ± 5). This is the best clue we have: it seems to go with **how supernovae were chosen**.
- Brighter ones give sharper data, which makes any flaw in the template easier to see. A rough estimate says this is big enough in some surveys, but not in SDSS or DES. It also predicts a strong effect in Foundation, where there isn't one. So that isn't the whole story.
- Allowing for colour, width and data quality cuts it to −14 ± 5.
- It isn't a steady slope. The best-fitting fifth is 19 mmag faint and the fourth fifth is 23 mmag bright, but the worst fifth is about normal.
- [Scolnic et al.](https://arxiv.org/abs/2112.03863) (section 2.2) checked good against bad fits, building on earlier work on SNLS, and saw "insignificant differences". We didn't find anyone reporting the trend across the whole sample.
- Some analyses drop supernovae on fit quality, so if this is real, where you put the cut moves your distances slightly.

## Where else each one should show up

Written before looking. Someone else should test them.

| Pattern | Prediction |
| --- | --- |
| P11 | In a different spectroscopically confirmed sample, such as ZTF's second release, residuals fall by 10 to 30 mmag per standard deviation of ln(chi-squared/degrees of freedom). In a sample without spectra, there's no slope |
| D14 | Subtracting each chip and season's median shift makes DES supernovae look closer to their hosts' centres, and removes the compass preference |
| P21 | A table that includes the shared motion gives a chi-squared per pair close to 1 in the new combined catalogue |
| P19 | Already fails in DES, so we make no prediction |

We don't think any of these needs an idea from our list of 1,000. None should be matched to a physics theory.

## What we looked for and didn't find

These are the sizes we'd have caught, from planted fakes ([CALIBRATION.csv](CALIBRATION.csv)).

- **One side of the sky brighter than the other:** nothing. A 40 mmag tilt would be caught every time and 20 mmag about 40% of the time.
- **A repeating wiggle in distance:** nothing. We'd catch 60 mmag every time and 30 mmag about 60% of the time.
- **A DES field or camera chip that's off:** nothing. We'd catch one field off by 50 mmag about 75% of the time, or a 50 mmag scatter between chips every time.
- **Moon phase, season, day of the week, calendar date, host mass, host colour, neighbours in space or time:** nothing.
- **Survey against survey, within Pantheon+:** offsets match the stated errors (p = 0.87).
- **Supernovae against galaxy distances:** both want the same amount of matter, 0.32 and 0.30 (p = 0.43).
- **Lensed quasars:** the expansion rate seems to fall with lens distance (p = 0.046). [Wong et al.](https://arxiv.org/abs/1907.04869) reported this in 2019. With six lenses there's no hidden half, so it can't count.

Seven more tests, not counting the quasars, gave p between 0.02 and 0.06. We'd expect about two by luck. Some of them overlap: P01 and P08 both follow Milky Way dust. A few small calibration effects may be hiding there, but none was strong enough to lock.

On scrambled data, 5.5% of 1,120 tests fell below 0.05, which is about right. The outlier test was a bit too jumpy (7 of 40), so we repeated it with a stricter comparison. It still gives 0.0007 and 0.0002.

## How we did it

1. We matched three published matter densities before starting: Pantheon+ 0.332 ± 0.018 (published 0.334 ± 0.018), DES 0.330 ± 0.015 and DESI 0.2975 ± 0.0086.
2. We split supernovae at random, half and half, within each survey (seed 20261226). Repeat measurements of one supernova, and entries in both catalogues, stay in the same half. See [SPLIT.csv](SPLIT.csv).
3. Every distance test uses the full error table and refits the matter density. Most get their odds by shuffling within the same survey and distance range.

### Limits

- We ran 45 tests, five more than planned. All are counted.
- Pantheon+ and DES share 339 supernovae, so they aren't independent.
- We checked whole-sample fits before splitting, to be sure we'd read the files properly.
- The first hidden run crashed before giving any result, because one supernova has no spare data points. We fixed that and noted it in LOCKED.md.
- DESI was to be split by date: the first release as the open half and the new information in the second as the hidden half. Its test wasn't strong enough to lock. The galaxy ages were split by paper, with the same outcome.
- We didn't use Union3. Its per-supernova inputs are in a file format that can run code when opened, so we left it shut.
- Everything under "What's behind each one" came after the hidden test and uses both halves.

## Run it again

Download the files in [SOURCES.md](SOURCES.md), set `EXPANSION_DATA` to that folder, then run `scripts/01` to `08` in order. `06` refuses to run twice, so move HIDDEN.csv first. Outputs from the checks are in [results/](results/).
