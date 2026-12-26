# A newer survey seems to disagree with us

Added 26 December 2026, after [RESULT.md](RESULT.md). One agent did this, and nobody has refereed it.

**The question.** We think about 34,000 Sloan distances in Cosmicflows-4 were entered with the wrong sign. DESI has since measured many of the same galaxies. Does it agree with the distances as listed, or with our corrected ones?

**What we could use.** DESI's distance table isn't public yet. The paper ([arXiv 2512.03226](https://arxiv.org/abs/2512.03226), Data Availability) says it will be once all the papers are accepted. But its Figure 15 plots DESI against Cosmicflows-4 for 12,833 shared galaxies with this kind of distance.

## What we found

1. **DESI's plotted distances agree with the list as it stands (NUMERICAL).** We simulated the figure both ways. With opposite signs the scatter should be about 0.9 mag. The real one is about 0.2 to 0.3 mag, which matches the same sign.
2. **DESI's own formula has the minus sign.** Equation 18 is modulus = redshift modulus - 5 x ratio. That's what we say Cosmicflows-4 should have used.
3. **Supernovae can't settle it (NUMERICAL).** In shared groups, supernova distances follow the other surveys' distances (correlation +0.38 +/- 0.11, 120 groups) but not Sloan's as listed (-0.05 +/- 0.09, 93 groups). Correct Sloan distances should do better than that. Reversed ones should give a clear minus, and we don't see that either.

## What it could mean

- **We're wrong.** Something in how we read the Sloan ratio or the list is off, and the list is right.
- **The figure has the same slip.** If DESI's points were also plotted with a plus sign, two reversed sets would agree with each other.
- **DESI used a different copy of Cosmicflows-4** from the one served by VizieR.

We can't tell which. Three things still point to a reversal: the published formula, the sizes of the galaxies, and 45 galaxies in both Sloan and 6dF that the list enters with opposite signs. DESI's fit of listed against listed distances wouldn't reveal a slip by itself, because the redshift sets most of both numbers.

**So this is a question for the authors, not a finding to announce.** The original database (edd.ifa.hawaii.edu) was still down on 26 December 2026.

## Why it matters

Large-scale galaxy flows measured from Cosmicflows-4 are used to test standard cosmology. [Nusser and Tully](https://arxiv.org/abs/2608.14265) (August 2026, abstract) find that Sloan and 6dF favour different sizes of flow. If the Sloan part is reversed, that comparison would need redoing. We haven't tried it.

## Rerun it

`scripts/desi_figure.py` and `scripts/other_distances.py`. Both use the files in [the galaxies team's list](../../galaxies/SOURCES.md).
