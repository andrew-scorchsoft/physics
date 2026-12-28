# Why our peak curvature reads 765 and a published figure reads 407

**28 December 2026. Very likely explained. It doesn't change the paper's conclusions, as far as we can see.**

We solve the same equations as [Crisford, Horowitz and Santos (2017)](https://arxiv.org/abs/1709.07880). Our solutions match theirs. But at strength 8.5 and the weak gravity charge, we get a largest curvature of 765, and their figure reads 407. An expert would ask why, so we had to find out whether we'd made a mistake.

**Our number holds up.** Four separate programs give it, and the part of the curvature that comes from the fields alone already reaches 753.

**What reproduces their curve.** The first version of the paper studied a heavier particle, with lowest energy 4. Later versions moved to 2. If the curvature is worked out from the field equations with the particle's settings still at 4, all 81 plotted points from 0.96 to 1 come out to about 0.01%, and so do the curve's small kinks.

| Charge ÷ weak gravity charge | Their figure | Settings for 4 | Settings for 2 |
| --- | --- | --- | --- |
| 1 | 407.0 | 407.0 | 765 |
| 0.98 | 617.7 | 618.6 | 1,169 |
| 0.97 | 870.4 | 870.9 | 1,589 |
| 0.96 | 1,546.8 | 1,548.6 | 2,629 |

(This table takes the true maximum. Using the grid of 151 points that the kinks point to brings the match to 0.01%.)

## What we can't say

- **We haven't seen the authors' code.** That a setting was carried over is our inference. We may have misunderstood how they worked it out.
- The last few points, below 0.9595, don't fit as well.
- We couldn't open the journal version, so its figure is unchecked.
- A scalar-free curvature plot in another paper, 2401.07866, still doesn't match ours, and this can't be the reason.

## Why it matters little

The figure is there to show that the curvature climbs steeply as the charge falls. It still does. At strength 8.5, using the other settings moves the critical charge by about 0.0015.

## How it was checked

One agent found it after trying a very large number of formulas, so chance was a real worry. [A referee](referee/REPORT.md) wrote a separate solver and separate curvature code, then tested it in four new ways. The best one is that the same recipe also reproduces the figure in the paper's first version. [The first report](REPORT.md) says "solved" and "73 points" where it should say "very likely" and "81".
