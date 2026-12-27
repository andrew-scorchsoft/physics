# Light particles: does the charge that matters really head for the weak gravity charge?

**27 December 2026. NUMERICAL. Two separately written codes agree to about four figures, and three published curves disagree with both.** A referee is now building a third code, using the 2017 paper's own method, to find out why. Until that's done, treat this as open. [First agent's report](REPORT.md). [The check](../heavy/repeat/REPORT.md#light-scalar-check).

This is the 2017 paper's own case ([1709.07880](https://arxiv.org/abs/1709.07880)): a light particle (Δ = 2) and an edge field that fades as 1/r⁸. The agent wasn't told what we expected.

## What the paper says

It finds the smallest charge that keeps everything smooth, for each strength of the edge field, up to strength 10. There, the smallest charge is "just half a percent lower than qW and this difference is clearly decreasing with a" (section IV). It concludes that the limit "appears to be precisely the weak gravity bound".

## What we find

**The smallest charge rises, peaks, and then falls again.** It never reaches the weak gravity charge.

| Strength of the edge field | Smallest charge ÷ weak gravity charge | Second code | [1709.07880](https://arxiv.org/abs/1709.07880), Fig. 8 | [2008.02513](https://arxiv.org/abs/2008.02513) | [2401.07866](https://arxiv.org/abs/2401.07866), Fig. 8 |
| --- | --- | --- | --- | --- | --- |
| 8.5 | 0.9552 | | 0.954 | 0.956 | 0.956 |
| 9.0 | 0.9747 | 0.9747 | 0.977 | 0.976 | 0.980 |
| 9.5 | 0.9814 | 0.9814 | 0.991 | 0.985 | 0.991 |
| 10.0 | 0.9818 | 0.9818 | 0.995 | 0.992 | 0.994 |
| 11.0 | 0.9736 | 0.9736 | stops at 10 | 0.998 | stops at 10 |
| 12.0 | 0.9601 | 0.9601 | | stops at 11 | |
| 14.0 | 0.929 (least certain) | | | | |

The second agent wrote its own code and wasn't told either answer. It had already seen some published curvature values at strength 8.5, but nothing about where solutions stop. In both codes the solutions turn back smoothly at a finite curvature, instead of blowing up. The published values are read from figures. The second code also followed 0.99 times the weak gravity charge from strength 6.32 up to 15.6 with no break, right through the region that 2008.02513 calls singular.

- **The peak is 0.982, near strength 9.8.** At 0.97 times the weak gravity charge, smooth solutions stop at strength 8.83 and come back at 11.30.
- **We'd predicted that they come back.** On this page's parent, before any of these runs: "Δ = 2 at 0.97 of the weak gravity charge: smooth solutions should come *back* at strengths well above 10. The usual reading of the 2017 paper says they shouldn't."
- **Why we expected it.** At very strong fields the middle acts like a large flat black hole, and for a light particle that asks for much less charge. So the curve has to come down in the end (ARGUED).

## The published curves have already flattened

We read the last points straight from the figure files.

| Strength | 1709.07880, version 3 | 2401.07866 |
| --- | --- | --- |
| 9.6 | 0.9925 | 0.9917 |
| 9.8 | 0.9945 | 0.9929 |
| 9.9 | 0.9949 | 0.9933 |
| 10.0 | 0.9950 | 0.9935 |

In the 2017 paper's curve, the last step up is about 0.0001, eight times smaller than the one before it. A curve on its way to 1 can slow down like this, but so can one that's about to turn over. These two figures can't tell which, because both stop at 10.

**Correction, 27 December 2026: another published curve goes further, and it contradicts ours.** We first said that the published curves stop at 10. [A full search](PRIOR-WORK.md) found that [2008.02513](https://arxiv.org/abs/2008.02513) goes on to 11 for the same case, and it's still rising there: 0.992 at 10 and 0.998 at 11, against our 0.982 and 0.974. Those are read from a figure. So there are three published curves, from two groups, against two codes of ours. The search found nobody who describes a curve that turns over.

**The deciding test:** strength 11 with a charge of 0.985 times the weak gravity charge. We say a smooth solution exists. That paper says it doesn't.

## What's wrong, or might be

- **We disagree with three published curves above strength 9.** At strength 10 they're 1.0% to 1.3% higher than ours, and close to each other. They come from two separate groups. We agree up to 9. We don't know why. Two separate codes of ours agree, but both use the same equations and similar methods, so it could still be us.
- **Our peak curvature is about 1.8 times the published one** at strength 8.5. Both our codes agree: 763 against 758, where the published curve reads about 407. That's also unexplained.
- **Our first idea for the cause fails.** They find the limit by extending a straight line to where the curvature would become infinite. Doing that with our numbers gives an answer that's too low, not too high.
- **A static solution isn't the whole story.** Turning the field up slowly at 0.97 still runs into the gap between 8.83 and 11.30. So the paper's main worry, that something goes wrong below the limit, would still hold there. What changes is the size of the limit, and whether it's *exactly* the weak gravity charge.

## What it would mean if it holds

The charge that protects would be 0.982 times the weak gravity charge for this field. For a field fading as 1/r, [an earlier run](../full/REPORT.md) gave about 0.89. If the peak moves about like that as the field's shape changes, then the match with the weak gravity charge is close, but it isn't a law. Heavy particles miss on the other side. So this is what to test next.

**What would kill it:** an independent code that finds no smooth solution at strength 10 and 0.985 times the weak gravity charge. **The first try, 27 December 2026: it found one,** on three grids and in two coordinate systems. The referee's code will be the second try.

## Prediction: other edge fields

Committed on 27 December 2026, before any of these runs. CONJECTURE. Still Δ = 2:
- For fields that fade as 1/r⁴ and 1/r², the curve also rises, peaks and falls.
- The peak gets lower as the field gets broader: below 0.982 for 1/r⁴, and lower again for 1/r², but above 0.89.

**What would kill it:** a peak that's the same for every shape, or a curve that reaches 1.
