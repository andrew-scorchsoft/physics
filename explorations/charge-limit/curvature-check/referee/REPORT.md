# Referee: does the leftover setting explain the published curvature figure?

28 December 2026. One AI agent with its own solver. No specialist has checked it.

**Verdict: the claim stands, with changes to the wording.** I tried to break it with my own solver, my own curvature code and my own reading of the figure, and couldn't.

**Odds**
- About 98% that the formula is what the plotted curve contains.
- About 95% that the reason is a Delta = 4 setting left over from v1. We haven't seen their code, so that part stays an inference.

## What I checked

**1. The figure.**
- I read the dots from the glyph positions in the vector file: 406.98, 617.74, 870.42 and 1546.85 at 1, 0.98, 0.97 and 0.96.
- The v2 and v3 K files are byte-identical (made 30 Nov 2017).
- The caption and text define K = L^4 R_abcd R^abcd, so it isn't a different definition.

**2. The true K, from my own code** (generic 4D tensors, started from pure AdS, paper's gauge):

| q/q_W | 1 | 0.99 | 0.98 | 0.97 |
|---|---|---|---|---|
| True max K | 765.3 | 926.8 | 1169.5 | 1589 |

- 765 and 1589 are confirmed.
- At 0.96 my grid wasn't fine enough (2621 to 2675), so I only roughly support 2629.
- We have the same solution as the authors: the scalar response at a = 8.5, q_W is 12.0885 in both my run and their figure.
- 407 can't be the true maximum. The part of K fixed by the fields and first derivatives alone (2 Ric^2 - R^2/3) already reaches 753.

**3. The leftover formula, my own version.** It gives 407.4, 487.2, 618.0 and 870.7 at 1, 0.99, 0.98 and 0.97. The published values are 407.0, 486.3, 617.7 and 870.4. My numerical noise is about 0.1%.

**Is it a coincidence?** No. Four tests they hadn't done:
- **Kinks.** The published curve has small kinks where the maximum jumps from one grid point to the next. The slope between kinks gives the grid point without using the height. The 14 smooth stretches from 0.964 to 1 land on points 92, 93, ... 105 of a 151-point Chebyshev grid. They are consecutive whole numbers to within 0.08, and the heights agree there to about 0.1%.
- **Eight points they missed.** Their file has 73 of the 81 dots between 0.96 and 1, because it was read from the simplified line. The other eight, from my reading, match their formula to 0.002%.
- **Real freedom.** I counted every simple on-axis way to build K: 25 routes, times 8 patterns of old and new settings. Of those 200, this one is within 0.17% at four charges. The next best is 2.8% off.
- **Free fit.** Letting m^2, the power of y, the scalar's overall factor and the Maxwell weight float (q/q_W >= 0.975) gives 4.00, 3.98, 1.99 and 1.00.
  - Two rival routes fit equally well over that range, but only with absurd values, such as a Maxwell weight of about -1 or 0.

**4. Out of sample: v1's K figure.**
- Using v1's equations as printed, I get 103.92, 129.99, 168.57 and 206.27 at q/q_W = 1, 0.97, 0.94 and 0.92. Published: 103.89, 129.90, 168.65 and 206.38.
- v1 alone picks the same route out of the 25 (0.07%, next best 1.1%). So for v2/v3 the only real choice was which old settings were left in: 8 options.
- With the correct settings, the same route gives the true K, so it fails where it should.

## What to change in their report

- "All 73 plotted points" is wrong. There are 81 dots from 0.96 to 1. All 81 fit: rms 0.014%, worst 0.11%.
- The 0.02% needs the 151-point grid, which is inferred. The paper never states a grid. Without it, the formula is up to 0.39% high.
- "No free constants" should be "no continuous ones". The route, the leftover pattern and the grid were chosen, though v1 fixes the first and third.
- It isn't all of v1's stress tensor. The overall factor of 2 is v2's; only m^2 and the ansatz powers are old.
- The maximum sits on the axis (x = 0), so the figure can't test the (1-x^2)^4 power. That part comes only from v1's ansatz.
- The match fails for the last few dots below 0.9595: up to 1.4% at 0.9575, and more at the edge by their own account. Unexplained.
- "Solved" and "comes from" should be "is reproduced by". Their report otherwise treats the authors fairly.

## Already known or fixed?

- I found no erratum. Crossref lists no update to the paper, two web searches found nothing, and arXiv v3's "one plot corrected" is the critical-charge figure.
- Crisford's thesis (August 2019, chapter 7) covers this work but has no such K figure and no different numbers.
- I skimmed four related papers from two groups (1901.11096, 1906.00235, 2008.02513, 2401.07866). None corrects it or plots this case.
- **Gap:** I couldn't open the journal PDF or the Cambridge repository copy (blocked), so the journal figure is unchecked.

## Does it matter?

Barely. K still climbs steeply as q falls, which is all the text uses the figure for.

- **Critical charge at a = 8.5:** the shift is confirmed, about 0.0015. Using their data and my reading from 0.957 to 0.962, I get 0.9488 with the wrong K and 0.9474 with the right one.
- The absolute value moves more than that with the fitting range (0.943 to 0.949), so quote the shift, not the values.
- **One caution:** v3 says critical charges come from extrapolating 1/K, so the same routine may have fed the critical-charge figure. We only tested a = 8.5. Say "we see no effect on the conclusions", not "nothing depends on it".

## What could be said to the authors

I wouldn't send an email just for this. It would fit as a short note in a message sent for a better reason:

> "In the figure of the maximum Kretschmann scalar in arXiv:1709.07880v3 (a = 8.5, n = 8, Delta = 2), we read about 407 at q = q_W, whereas we find about 765 for a solution whose scalar response matches yours. We can reproduce your curve closely if K is evaluated using the field equations with m^2 = 4 and the Delta = 4 form of Phi from v1, so we wondered whether that setting had been carried over. It doesn't seem to affect your conclusions, and we may of course have misunderstood how K was computed."

Don't mention v1's inconsistent printed equations. v2 fixed them.

**Has this met the project's bar?** No. It's a small correction to one diagnostic plot.

**Not done:** 0.96 at full accuracy, v1 below 0.92 q_W, and any other a.
