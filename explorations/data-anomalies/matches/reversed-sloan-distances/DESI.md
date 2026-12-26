# DESI seems to disagree with us, but raw galaxy sizes back us

> [!NOTE]
> **Corrected the same day by [CHECK.md](CHECK.md).** A separate agent confirmed that the published copies run backwards. It also showed that DESI doesn't agree with those copies. The orange markers in DESI's figure show that its own distances have the right sign, so DESI must have used a different copy, most likely the authors' own database. The first explanation below, "the figure has the same slip", is **FALSE**.

Added 26 December 2026, after [RESULT.md](RESULT.md). One agent did this, and nobody has refereed it.

**The question.** We think about 34,000 Sloan distances in Cosmicflows-4 were entered with the wrong sign. DESI has since measured many of the same galaxies. Does it agree with the distances as listed, or with our corrected ones?

**What we could use.** DESI's distance table isn't public yet. The paper ([arXiv 2512.03226](https://arxiv.org/abs/2512.03226), Data Availability) says it will be once all the papers are accepted. But its Figure 15 plots DESI against Cosmicflows-4 for 12,833 shared galaxies with this kind of distance.

## What we found

1. **DESI's plotted distances agree with the list as it stands (NUMERICAL).** We simulated the figure both ways. With opposite signs the scatter should be about 0.9 mag. The real one is about 0.2 to 0.3 mag, which matches the same sign.
2. **DESI's own formula has the minus sign.** Equation 18 is modulus = redshift modulus - 5 x ratio. That's what we say Cosmicflows-4 should have used.
3. **Supernovae can't settle it (NUMERICAL).** In shared groups, supernova distances follow the other surveys' distances (correlation +0.38 +/- 0.11, 120 groups) but not Sloan's as listed (-0.05 +/- 0.09, 93 groups). Correct Sloan distances should do better than that. Reversed ones should give a clear minus, and we don't see that either.

## A check that uses nobody's formula

Agreement with DESI made us doubt the find, so we went back to raw Sloan measurements and ignored the published ratios.

This kind of distance rests on one idea: elliptical galaxies with the same star speeds and surface brightness are about the same true size. So at the same redshift, the one that looks bigger must be nearer.

**The list has it backwards (NUMERICAL).** We sorted galaxies into 1,167 narrow boxes of redshift, star speed and surface brightness. In each box we compared the biggest-looking third with the smallest-looking third. The bigger ones look 1.43 times bigger, so they should be listed about 0.78 mag nearer. They're listed 0.80 +/- 0.01 mag **farther**, and the direction is wrong in every box. A fit to all 34,045 galaxies agrees: +5.7 for size where -5 is expected, and -5.8 for star speed where about +6 is expected.

## What it means now

The VizieR copy really does run the wrong way for these galaxies. So DESI's agreement needs another explanation. We can think of two, and we haven't shown either:

- The figure has the same slip, so two reversed sets agree with each other.
- DESI compared against a copy of Cosmicflows-4 that isn't the one on VizieR.

We don't know what the authors' original table says. The database (edd.ifa.hawaii.edu) was still down on 26 December 2026. The raw-size check was done by one agent and hasn't been refereed. So we should ask the authors, not announce it.

## Why it matters

Large-scale galaxy flows measured from Cosmicflows-4 are used to test standard cosmology. [Nusser and Tully](https://arxiv.org/abs/2608.14265) (August 2026, abstract) find that Sloan and 6dF favour different sizes of flow. If the Sloan part is reversed, that comparison would need redoing. We haven't tried it.

## Rerun it

`scripts/raw_sizes.py`, `scripts/desi_figure.py` and `scripts/other_distances.py`. They use the files in [the galaxies team's list](../../galaxies/SOURCES.md).
