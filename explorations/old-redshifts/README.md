# Did an old software fault leak into measurements of gravity's pull on light?

**[D24](../../DIRECTIONS.md#d24) · Started 27 December 2026 · Parked. One paper cleared, one still unsettled.**

Older Sloan redshifts read about 10 to 15 km/s low for galaxies full of old stars ([A03](../../ANOMALIES.md#a03)). A [2011 paper](https://arxiv.org/abs/1109.6571) used Sloan redshifts to measure gravity reddening the light from galaxy clusters, and found 7.7 km/s, give or take 3.0. But it used Sloan's seventh data release, whose redshifts came from different software that we've never tested.

**So the first question is whether release 7 has the fault at all.** If it doesn't, the 2011 paper is safe.

**The rule, written down before looking:** take galaxies with a main-sample redshift in release 7 and in release 18, plus a DESI or MaNGA redshift where there is one. Measure how the offset changes from the youngest fifth to the oldest fifth, by D4000. If release 7's change is less than half of release 18's, call release 7 clean enough and drop the 2011 claim. If it's more than half, the claim goes on to a frozen test. The method and predictions are in [the first report](../look-sideways/real-world/REPORT.md).

## Where it stands

1. **Release 7 has the fault, and it's worse there** (NUMERICAL, one agent, no referee). Its size with star age is 1.08 times release 18's against MaNGA, and 1.27 times against DESI. The rule above said "clean" only below half. [Report](REPORT.md)
2. **So the 2011 claim goes on to a real test.** [P16](../../PREDICTIONS.md#p16) and [P17](../../PREDICTIONS.md#p17) were written down and pushed before anyone looked at DESI's redshifts for these galaxies. A different agent ran them.
3. **The 2011 cluster measurement is still unsettled** ([P16](../../PREDICTIONS.md#p16): no result). We expected a shift of -6 km/s and got -6.5 ± 1.65. That looks right, and the galaxies' ages alone predict -5.8. But our rule needed an error of 1.5 or less, so it doesn't count. We'd guessed the error at half its real size.
4. **The 2017 BOSS paper is cleared of this fault** ([P17](../../PREDICTIONS.md#p17): passed), at +0.04 ± 0.26 km/s where 3.3 was needed to fake its signal. Part of that zero is cancellation, though: the difference drifts with distance.

[Test report](test/REPORT.md) · [Plan](test/PLAN.md). All NUMERICAL, and no referee has checked the tests.

## What would bring us back

- **Which redshifts did the 2011 paper use for the galaxies around each centre?** If they came from release 7's main list, the correction makes its signal bigger. If they came from the MPA-JHU list, it makes it slightly smaller. The paper doesn't say, so no measurement of ours can correct it yet.
- **A new prediction on clusters not used here,** with limits set from the real scatter (about 50 km/s a pair).
- **Why does BOSS minus DESI change with colour and distance?** Anyone splitting these galaxies by colour to look for gravity's effect would need to know.
