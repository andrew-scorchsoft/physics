# Did an old software fault leak into measurements of gravity's pull on light?

**[D24](../../DIRECTIONS.md#d24) · Started 27 December 2026 · In progress. Nothing here is a result yet.**

Older Sloan redshifts read about 10 to 15 km/s low for galaxies full of old stars ([A03](../../ANOMALIES.md#a03)). A [2011 paper](https://arxiv.org/abs/1109.6571) used Sloan redshifts to measure gravity reddening the light from galaxy clusters, and found 7.7 km/s, give or take 3.0. But it used Sloan's seventh data release, whose redshifts came from different software that we've never tested.

**So the first question is whether release 7 has the fault at all.** If it doesn't, the 2011 paper is safe.

**The rule, written down before looking:** take galaxies with a main-sample redshift in release 7 and in release 18, plus a DESI or MaNGA redshift where there is one. Measure how the offset changes from the youngest fifth to the oldest fifth, by D4000. If release 7's change is less than half of release 18's, call release 7 clean enough and drop the 2011 claim. If it's more than half, the claim goes on to a frozen test. The method and predictions are in [the first report](../look-sideways/real-world/REPORT.md).

## Where it stands

1. **Release 7 has the fault, and it's worse there** (NUMERICAL, one agent, no referee). Its size with star age is 1.08 times release 18's against MaNGA, and 1.27 times against DESI. The rule above said "clean" only below half. [Report](REPORT.md)
2. **So the 2011 claim goes on to a real test.** [P16](../../PREDICTIONS.md#p16) and [P17](../../PREDICTIONS.md#p17) were written down and pushed before anyone looked at DESI's redshifts for these galaxies. A different agent runs them.
