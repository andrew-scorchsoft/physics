# Prediction: where heavy particles run out, and why the large black hole rule decides it

**27 December 2026, committed before any of it was tested.** CONJECTURE. Written after reading the [independent repeat](heavy/repeat/REPORT.md), so its throat radius at 1.02 times the weak gravity charge (0.7045) is known to us and doesn't count as a test. Nor do the ending strengths in that report.

## The idea

The repeat found that heavy-particle solutions can end with an endless throat. The space there is the inside of a small charged black hole of radius r, with a little star of particles infinitely far down. For the particle not to pour out into the throat, it has to be stable there:

> 1/4 + Δ(Δ − 3) L₂² − q² E² L₂⁴ > 0, with L₂² = 1/(6 + 1/r²) and E² = 3 + 1/r²

This is the usual test for a charged black hole at zero temperature (KNOWN), in our units. For heavy particles it holds only when r is *bigger* than some smallest size. When r is very large, it becomes q² < 2Δ(Δ − 3) + 3: the large black hole condition again.

So as the charge rises towards that line, the throat has to be bigger and bigger, and there's no throat big enough at the line itself. A bigger throat should need a stronger edge field. That would join the two rules together: the small-lump rule decides whether there's a star at all, and the large black hole rule decides whether it can always avoid ending in a throat.

## What we predict

1. **The throat radius at every ending is at least the smallest stable size:**

| Δ | Charge ÷ weak gravity charge | Smallest radius |
| --- | --- | --- |
| 8 | 1 (separate family) | 0.597 |
| 8 | 1.005 | 0.617 |
| 8 | 1.01 | 0.639 |
| 8 | 1.05 | 0.854 |
| 8 | 1.10 | 1.434 |
| 8 | 1.12 | 2.136 |
| 6 | 1 | 1.284 |
| 7 | 1 | 0.765 |
| 10 | 1 | 0.447 |

2. **The ending strength rises without limit** as the charge approaches √(2Δ(Δ − 3) + 3). For Δ = 8 that's 1.139 times the weak gravity charge. Above it, solutions never end in a throat.
3. **Δ = 6 at the weak gravity charge does end,** at a strength above 12.1.
4. **The radius doesn't depend on the shape of the edge field.** Far down the throat, the star can't tell what's outside. So a much simpler round problem, with no edge at all, should give the same radius as the full calculation, 0.7045 at 1.02 included.

## What would kill it

- A throat ending with a radius below the smallest stable size.
- The round problem gives a different radius from the full calculation by more than their errors.
- The round problem's radius stays finite as the charge reaches the line, or goes to infinity somewhere else.
- It's already published, for example as the known end points of charged stars in a box-like universe.

## What it would mean

If it holds, there are two different questions with two different answers. *Can space stay smooth with no black hole at any strength?* That would need the larger, large black hole charge. *Is anything exposed?* Perhaps not, even below it, because the ending is a horizon and not a blow-up. That second part is about static solutions only.

## Added after the search for earlier work, 27 December 2026

The prediction above stays as we wrote it. No test results had come back when this was added. [The full search](PRIOR-WORK-THROATS.md) found:

- **The wording of point 1 has a gap.** The stability test only fails *between* two sizes. At Δ = 8 and the weak gravity charge, that's radii from 0.111 to 0.597. Very small throats pass it too, so something else has to rule them out. A throat ending with a radius *between* the two sizes would kill the prediction. One with a very small radius wouldn't, but it would mean our explanation is incomplete.
- **Parts are KNOWN.** The stability formula is eq. 39 of [1610.03496](https://arxiv.org/abs/1610.03496). A charged star that looks like a black hole at zero temperature from outside is in [1301.2452](https://arxiv.org/abs/1301.2452), and the magnetic version is older ([hep-th/9905223](https://arxiv.org/abs/hep-th/9905223), [1010.4178](https://arxiv.org/abs/1010.4178)). The two critical charges for light particles are in [1606.00830](https://arxiv.org/abs/1606.00830).
- **We found nobody saying** that for heavy particles these endings fill the gap between the two charges, that the throat's size grows without limit at the larger one, or that this decides what happens under a localised edge field.
- **An extra test, on somebody else's numbers.** [1209.2378](https://arxiv.org/abs/1209.2378) studied heavy charged stars in 2012 (Δ = 11.6) and found a largest mass it doesn't explain. If we're right, its largest masses are throat endings.
- **"Hidden" is only a maybe.** Nobody has shown that hovering black holes actually form. The authors of the 2017 match raised that idea themselves, for charges below the weak gravity one.

## The round problem, and exact numbers to test, 27 December 2026

A second agent solved the round problem without being told any of this. [Its report](throats/REPORT.md). NUMERICAL, two methods, one agent, not refereed.

- **Point 2 holds in the round problem.** Solutions exist only up to the large black hole line, 1.1388 times the weak gravity charge at Δ = 8, and the throat's size grows without limit there.
- **Point 1 holds there too,** and near the top the throat is exactly the smallest stable size.
- **The gap about tiny throats closes.** The round problem picks out one size, and it's never one of the tiny ones on the main branch.
- **There's a lower limit as well,** which we didn't predict: no throat endings below 0.934 times the weak gravity charge at Δ = 8. For Δ = 2 there are none at all.

**So point 4 now has exact numbers.** Another agent is measuring the throats in the full calculation, and hadn't reported when this was committed. If we're right, it should find:

| Δ | Charge ÷ weak gravity charge | Throat radius | |
| --- | --- | --- | --- |
| 8 | 1 (separate family) | 0.6215 | |
| 8 | 1.005 | 0.642 | read between computed points |
| 8 | 1.01 | 0.663 | read between computed points |
| 8 | 1.02 | 0.7067 | already compared: the full calculation gave 0.7045, 0.3% lower, before its throat had fully settled |
| 8 | 1.05 | 0.863 | read between computed points |
| 8 | 1.10 | 1.434 | may need a very long throat to settle |
| 6 | 1 | 1.284 | may need a very long throat to settle |
| 7 | 1.02 | 0.904 | |
| 10 | 1.02 | 0.549 | |

A settled throat that's more than 1% from these would kill point 4.

## How it did, 27 December 2026

The measurements came in about 15 minutes after the numbers above were committed. NUMERICAL. The agent who made them hadn't seen the prediction. [Its report, under "Throat sizes"](heavy/repeat/REPORT.md).

| Δ | Charge ÷ weak gravity charge | We predicted | Full calculation | |
| --- | --- | --- | --- | --- |
| 8 | 1 (separate family) | 0.6215 | 0.6215 ± 0.0002 | Right |
| 8 | 1.005 | 0.642 | 0.6420 ± 0.0002 | Right |
| 8 | 1.01 | 0.663 | 0.6629 ± 0.0003 | Right |
| 8 | 1.02 | 0.7067 | 0.7067 ± 0.0001 | Right. We'd seen an unsettled value of 0.7045 |
| 8 | 1.05 | 0.863 | 0.8621 ± 0.0004 | Right. We'd read 0.863 between points, and the round problem really gives 0.8621 |
| 8 | 1.10 | 1.434 | 1.442 ± 0.003 | 0.6% off. That's more than the quoted error, and the throat isn't yet round |
| 10 | 1.02 | 0.549 | 0.5489 ± 0.0001 | Right |
| 6 | 1 | 1.284 | 1.284 ± 0.003 | Agrees, but it hadn't settled. The longest throat reached 1.257 |
| 7 | 1.02 | 0.904 | not run | |

- **Point 1** (no throat smaller than the stable size): held in the seven that reached the limit. Δ = 6 was still below it, at 1.257, and heading for it.
- **Point 2** (the ending strength runs off as the charge nears the large black hole line): fits so far. The endings go 9.68, 10.74, 15.22 at 1.02, 1.05 and 1.10. Nothing closer to the line has been run.
- **Point 3** (Δ = 6 ends above 12.1): looks right. It extrapolates to about 13.95, but the end hasn't been reached.
- **Point 4** (the size doesn't depend on what's outside): held, for one shape of edge field. Other shapes haven't been tried.

**Something we hadn't predicted:** for this edge field, all the endings we have lie on one curve of strength against throat size, whatever the particle. That's probably the curve for a black hole at zero temperature hovering above the edge with no particle around it. If so, the round problem and that one curve together give every ending, without the full calculation.

**What's still missing:** a referee, a second code for the full throats, other edge fields, and whether any of this happens in time.

## What the referee changed, 27 December 2026

[The full report](throats/referee/REPORT.md): sound, with changes. It got six of the sizes with its own code. Three things above were too strong. The predictions stay as we wrote them, and these are the corrections:

- **"Solutions never end in a throat" above the line doesn't show that they never end.** They could end in some other way.
- **"The ending is a horizon and not a blow-up"** should say that curvature scalars stay finite. Tidal forces at the horizon probably grow without limit.
- **This tests one calculation against another** that uses the same equations. It backs our explanation, not a claim about nature.

## The extra test on the 2012 paper: passed, 27 December 2026

NUMERICAL. We said that the largest masses in [1209.2378](https://arxiv.org/abs/1209.2378) (Hu, Liu and Pando Zayas), which aren't explained there, would turn out to be throat endings. An agent who wasn't told that worked out where the paper's solutions end. [Its report](paper-2012/REPORT.md). They do end that way: a frozen star, with an extremal charged black hole outside it.

Then we ran our own round problem for the paper's particle (Δ = 11.61). It's a different method and different code, and the agent hadn't seen it. The charge is in the paper's units, where the weak gravity charge is 0.5806.

| Charge | Ending size, round problem | Ending size, the agent | Largest mass, both | Largest mass plotted in the paper |
| --- | --- | --- | --- | --- |
| 0.56 | 0.2927 | 0.2927 | 3.43 | 3.35 |
| 0.57 | 0.3579 | 0.3579 | 4.496 | |
| 0.58 | 0.4167 | 0.4167 | 5.613 | 5.45 |
| 0.60 | 0.5249 | 0.5249 | 8.141 | 7.74 |
| 0.65 | 0.8361 | 0.8361 | 20.05 | |
| 0.68 | 1.2294 | 1.2294 (partly fitted) | 49.45 | |
| 0.70 | 2.1038 | 2.1038 (partly fitted) | 207.3 | |
| 0.71 | 4.917 | not reached | 2426 | |

- **The paper's plotted masses are 1% to 5% low.** They're the last points computed. The solutions run a little further.
- **The bottom of the window explains another number in the paper.** It says a second branch appears at a charge it calls q1, and plots it from 0.558. Throat endings in our round problem start at 0.5576. The agent put the branch's start between 0.557 and 0.558.
- **The top fits too.** The size, and so the largest mass, heads to infinity at 0.7124, the large black hole line. We followed it directly to 0.7115, where the mass is about 10,700. The agent found no ending at 0.72 or 0.75.
- **What this doesn't show.** That paper's edge has the same strength everywhere, so this says nothing new about localised fields. Both calculations use the same equations. That lighter particles have stars that grow without limit above some charge was known months earlier ([1112.3979](https://arxiv.org/abs/1112.3979)), and so was the condition at the top ([0901.1160](https://arxiv.org/abs/0901.1160)). No referee has checked this part, and it still needs its own full search.

## The deciding test, 27 December 2026

Committed before running it. CONJECTURE. Δ = 8 with this edge field (n = 8):

- **At 1.20 times the weak gravity charge,** solutions with no black hole carry on past strength 25, well beyond the ending at 1.10 (about 15.2). The middle settles towards the flat solution that the referee found, instead of forming a round throat.
- **At 1.16,** the same, though the middle may take longer to settle.
- **At 1.12,** they end in a throat of radius 2.137, at a strength well above 15.2.

**What would kill it:** at 1.16 or 1.20 the solutions turn back, end in a throat or blow up at any strength we can reach. Then the large black hole charge isn't enough either, and only the throat explanation survives.

## How the deciding test went, 27 December 2026

NUMERICAL. The agent who ran it wasn't told what we expected. [Its report, under "Higher charges"](heavy/repeat/REPORT.md#higher-charges). No referee has checked this part.

| Charge ÷ weak gravity charge | We predicted | What happened | |
| --- | --- | --- | --- |
| 1.20 | Carries on past strength 25 | Carried on to 49.8, or 44.7 on three grids | Right |
| 1.16 | Carries on past strength 25 | Carried on to 48.4, or 38.5 on three grids | Right |
| 1.16 and 1.20 | The middle settles towards the flat solution, not a round throat | No round throat. The region above the star matches the flat solution's scaling to about 2%. But the very bottom isn't flat: it's a small, nearly round star that stops changing | Partly right |
| 1.12 | Ends well above strength 15.2 | Reached 22.17, with an estimated end at 22.5 ± 0.3 | Looks right. The end is an estimate |
| 1.12 | Throat radius 2.137 | 2.26 in the longest throat, heading for about 2.30 | **Not confirmed.** It's 6% to 8% too big |

- **The bigger claim survived its best chance to fail.** Nothing folded, ended or blew up at 1.16 or 1.20, out to more than three times the strength where the ending at 1.10 is. That's strong support, not a proof. No calculation like this can show that solutions never end.
- **The miss at 1.12 needs explaining.** Our radius is for a perfectly round throat. This one is still 15% too wide at its equator, and big throats need enormous length to become round. The same thing may be behind the 0.6% miss at 1.10. That explanation came after the result, so it doesn't count until it's tested. If the throat got round and stayed at 2.30, point 4 would be wrong for large throats.
- **Where exactly the switch happens is still a CONJECTURE.** Nothing was run between 1.12 and 1.16. The line is 1.139.

## A different edge field, and closer to the line, 27 December 2026

Committed before running any of it. CONJECTURE. Everything so far used one shape of edge field, which fades as 1/r⁸. If our explanation is right, the shape doesn't matter. Δ = 8 throughout.

**With a field that fades as 1/r³ instead:**
- At 1.02 and 1.05 times the weak gravity charge, the solutions end in throats of the **same sizes** as before, 0.707 and 0.862, though at different strengths.
- At 1.20, they carry on with no ending, well past the strength where the one at 1.05 stops. The star at the bottom settles to the same state as before: scalar 0.173 and curvature 47.5 at its centre.

**With the old field, at 1.15 times the charge:** they carry on, like 1.16. The redshift falls more and more steeply with strength, heading for the power −17.2.

**What would kill it:** a throat that has clearly settled at another size, or an ending at 1.15 or 1.20.

### How the second edge field did, 27 December 2026

NUMERICAL. The agent wasn't told what we expected. Nobody has refereed this part. [Its report](heavy/repeat/REPORT.md#another-edge-field).

| Test | We predicted | Result |
| --- | --- | --- |
| 1/r³ field, 1.02 | Throat radius 0.707, at a different strength | **Right.** 0.7067 ± 0.0001, ending at strength 5.061 instead of 9.677 |
| 1/r³ field, 1.05 | Throat radius 0.862, at a different strength | **Right.** 0.8621 ± 0.0003, ending at 5.631 instead of 10.739 |
| 1/r³ field, 1.20 | Carries on, with the same star at the bottom | **Right.** Carried on to 17.6, over three times the ending at 1.05, and settled to the same star |
| 1/r⁸ field, 1.15 | Carries on, power heading for −17.2 | **Right.** Carried on to 35, with a power of −17.35 |

All but the last stretch of the 1.20 run were done on three grids.

**The miss at 1.12 is now undecided, not explained away.** The agent worked out which radius the stability test really sees in a throat that isn't round, and wrote its method down before it looked. In the longest throat that's 2.05 and still growing, below our 2.137. The average radius, 2.26, isn't the right thing to compare. By the same measure the throat at 1.10 is at 1.417, just short of our 1.434. So neither has reached its predicted size yet, and neither has passed it.

## The shared curve is the bare black hole's, 27 December 2026

NUMERICAL, not refereed. Above, we guessed that all the 1/r⁸ endings lie on one curve because each one looks, from outside, like a black hole hovering above the edge with no particle around it. A new agent built that curve from scratch, with different code and no particle in it. We gave it the sizes but not the strengths, and it says it didn't open our notes. [Its report](hover/curve/REPORT.md).

| Δ | Charge ÷ weak gravity charge | Throat size | Strength where the full solutions end | Strength of the bare black hole of that size |
| --- | --- | --- | --- | --- |
| 8 | 1 (separate family) | 0.6215 | 9.137 | 9.1374 |
| 8 | 1.005 | 0.6420 | 9.264 ± 0.001 | 9.2640 |
| 8 | 1.01 | 0.6629 | 9.396 ± 0.002 | 9.3953 |
| 8 | 1.02 | 0.7067 | 9.677 ± 0.001 | 9.6772 |
| 8 | 1.05 | 0.8621 | 10.739 ± 0.003 | 10.7393 |
| 10 | 1.02 | 0.5489 | 8.7073 ± 0.0005 | 8.7074 |
| 6 | 1 | 1.284 | about 13.95, by extrapolation | 13.947 |

**So for heavy particles, two simple calculations give the ending without the full one.** The round problem gives the size, and the bare curve turns that size into a strength. For now that's shown for this edge field only.

**It makes the miss at 1.10 and 1.12 sharper, and it leans against us.**
- At 1.12 our size, 2.1365, would mean an ending at strength 21.09. The solutions had already reached 22.17 and were still rising. On the bare curve that strength belongs to a size of 2.261, and the longest throat's average radius is 2.262.
- At 1.10 our size, 1.4344, would mean 15.162. They had reached 15.174, on the coarse grid.
- So either those two throats end bigger than we predicted, or the strength peaks and comes back down as the throat gets even longer.
- The second could happen (ARGUED, after the fact, so it doesn't count until tested). A throat this big takes an enormous length to become round, and an out-of-round one has to be bigger to be stable. As it rounds off, the size it needs would fall back to ours.
- Either way, the solutions at 1.12 seem to end, and those at 1.15 don't. The switch near 1.139 doesn't depend on this.

## Point 4 fails for the biggest throats, and why, 27 December 2026

NUMERICAL. A fresh referee, who had seen all of our numbers, set out to break this page. [Its report](heavy/referee/REPORT.md). It got the smaller sizes again with its own code. Then it settled the misses at 1.10 and 1.12, against us.

**What we'd missed.** We assumed that only the throat's own stability matters. But the space just outside a big throat stays out of round for a very long way, and the particle can gather there too. At Δ = 8 with a 1/r⁸ field, that happens first once the charge passes about 1.09 times the weak gravity charge. Beyond that, the outside decides the size.

| Charge ÷ weak gravity charge | Our round problem: size, strength | The referee's rule: size, strength | Full solutions: size, strength |
| --- | --- | --- | --- |
| 1.10 | 1.4344, 15.162 | 1.4426, 15.228 | 1.442 ± 0.003, 15.22 ± 0.02 |
| 1.12 | 2.1365, 21.09 | 2.309, 22.58 | 2.32 ± 0.06, 22.8 ± 0.5 |

- **Point 4 is FALSE for big throats.** Above about 1.09 the size does depend on the edge field. The round problem then gives only the smallest size it could be. Up to 1.05 it's exact, for both fields we tried.
- **Our suggested way out is FALSE too.** The strength doesn't peak and come back down. It rises to its limit (ARGUED).
- **Point 1 still holds.** No throat is smaller than the stable size.
- **The endings on the bare curve still hold,** and the referee showed the same for the 1/r³ field: 5.0606 and 5.6301, against our 5.0606 and 5.6305.
- **The match to the 2012 paper isn't affected,** because everything there is exactly round.
- **Above the line, "heading for the power −17.2" was too strong.** At 1.15 it has already passed that and is still getting steeper. What the runs show is no ending as far as they went.

**This isn't a blind success for the new rule.** The referee had seen the numbers it explains. It's also ARGUED, not proved, its black holes come from one code, and it may have a rival. So it needs [its own test](#the-next-test-written-down-before-running-it-27-december-2026).

**Earlier work on the new rule.** [The search](PRIOR-WORK-NEW-POINTS.md) found no earlier example of the whole idea, but the parts are KNOWN:
- That a big hole's dents fade very slowly is in [2210.02473](https://arxiv.org/abs/2210.02473).
- [1302.6586](https://arxiv.org/abs/1302.6586) is the closest. It works out the critical charge of rippled black holes in nearly the same way, but only at temperatures above zero. It explains the change by the field being stronger in some places. That's the rival to our "slow fading" story, and we haven't ruled it out.
- [1007.3745](https://arxiv.org/abs/1007.3745) argues that for big *round* holes, the throat alone decides. We agree for round ones. What we'd add is that this fails when a big hole is out of round.

## The next test, written down before running it, 27 December 2026

**Nobody has run this yet.** The referee worked out what its rule says for other edge fields at 1.12 times the weak gravity charge, Δ = 8. Our older round problem gives a different strength each time, so a full calculation can tell the two apart.

| Edge field fades like | Round problem: ending strength | The referee's rule: ending strength and size | Gap in strength |
| --- | --- | --- | --- |
| 1/r⁶ (**the test**) | 17.792 ± 0.001 | **18.835 ± 0.005**, 2.279 | 1.04 |
| 1/r¹² (one grid, provisional) | 26.48 | **28.68**, 2.338 | 2.20 |
| 1/r⁸ (already run, not a test) | 21.088 | 22.58, 2.309 | 1.49 |

**The prediction (CONJECTURE).** The full solutions go past 17.79 with the 1/r⁶ field, and past 26.48 with the 1/r¹² field, with an endless throat still forming. They never pass 18.84 and 28.68.

**A sharper number (ARGUED, tuned on the 1/r⁸ run).** With the 1/r⁶ field, the strength is 17.79 when the clock at the centre runs about 3e-12 as fast as at the edge, give or take a factor of 5. It's 18.26 at about 3e-14, give or take a factor of 10.

**What would kill the new rule:**
- The strength stops rising, or turns back, below the referee's number by more than the errors. If it levels off at the round problem's number, our old point 4 was right after all.
- The solutions go past 18.84 or 28.68 by more than the errors.
- No throat forms.

**What this test can't do:**
- **It can't reach the ending.** The arithmetic runs out first, as it did for the 1/r⁸ field, 0.4 short. We'll score how far the solutions got, not a guess at where they'd stop.
- **It can't show that the size changes with the edge field.** We said above that it could. The sizes are too close together, 2.279 against 2.309, and we can only read them to about 0.04.
- **It can't rule out the rival,** that the field is simply stronger in some places. Both would let the outside decide.

The agent that runs it won't be told these numbers.

### How that test went, 27 December 2026

**The new rule passes, and the round problem fails again.** NUMERICAL. The agent wasn't told our numbers and used a different code from the referee's. [Its report](heavy/repeat/REPORT.md#two-more-edge-fields-at-112-q_w).

| Edge field | Round problem's ending | Strength reached, still rising | The referee's ending | The agent's own guess at the ending |
| --- | --- | --- | --- | --- |
| 1/r⁶ | 17.792 | **18.455** | 18.835 | 18.95 (+0.35, −0.15) |
| 1/r¹² | 26.48 | **28.077** | 28.68 | 28.9 (+0.7, −0.2) |

- **Both go past the round problem's number and stay below the referee's.** Neither turns back, and an endless throat is forming in both. Two grids agree on the strength to 0.001.
- **The sharper numbers pass too.** For 1/r⁶, the strength is 17.79 when the clock runs at about 1.2e-12, against our 3e-12 within a factor of 5. It's 18.26 at about 1.3e-14, against 3e-14 within a factor of 10.
- **The guessed endings fit,** though 28.68 is right at the lower edge of the agent's range. We said we wouldn't score guesses, so this is only a cross-check.

**What it doesn't settle:**
- **One shared, larger size would also fit.** The referee's rule gives slightly different sizes for each field, from 2.28 to 2.34. If they all ended at about 2.3 instead, these runs couldn't tell. So the reason for the size is still ARGUED.
- The rival, that the field is simply stronger in some places, isn't touched.

**Something nobody expected.** The star at the bottom is the same for all three edge fields. So is the throat's size *as the particle feels it*, to about 0.004, even though the throats have different shapes. By that measure, none has yet passed our smallest size, 2.1365. It looks as if the star fixes how big the throat has to feel, and the edge field only decides its shape (ARGUED).

## Where exactly the line is: less sure than we said, 27 December 2026

We'd said the ending strength grows without limit exactly at 1.1388 times the weak gravity charge at Δ = 8. For the throat alone, it does. But the referee followed its rule, with the outside included, to bigger throats:

| Throat size | 2.0 | 2.1365 | 2.3 | 2.6 | 3.0 |
| --- | --- | --- | --- | --- | --- |
| Charge where the throat fails | 1.11753 | 1.12000 | 1.12244 | 1.12585 | 1.12897 |
| Charge where the outside fails | 1.11552 | 1.11771 | 1.11990 | 1.12299 | 1.12590 |

The two don't come together as the throat grows, at least up to size 3. NUMERICAL, one code.

- **Still stands:** no ending of this kind can sit above 1.1388. The solutions at 1.15 fit that.
- **Now only a CONJECTURE:** that the endings carry on right up to 1.1388. With a localised edge field they could stop anywhere from 1.126 to 1.139. If the difference stayed as it is, it would be about 1.135.
- **What this doesn't touch:** at the weak gravity charge itself, and up to 1.12, heavy particles still run out.

## A test on somebody else's curve, written down before running it, 27 December 2026

[2209.07978](https://arxiv.org/abs/2209.07978) (2022) built round charged stars in the same kind of universe, with a particle at Δ = 6. One of its curves, at its charge setting e = 0.45, simply stops, and the paper doesn't say why. By our conversion that's 1.006 times the weak gravity charge, just inside the range where we say heavy particles run out (1 to 1.041 at Δ = 6). Its particle also interacts with itself, which ours doesn't, so this checks whether our rule reaches beyond our own set-up.

**Prediction (CONJECTURE), before anyone reruns it:**
1. At e = 0.45 the curve ends with an endless throat.
2. The throat's size is at least our smallest one: 1.415 times the size of the universe's curvature scale, which is **6.00 in the paper's units**. We expect it within 2% of that, because the particle fades to almost nothing far down the throat, where its self-interaction stops mattering.
3. At e = 0.5, which is above the range, the solutions carry on with no throat of this kind.
4. At e = 0.4, below the weak gravity charge, there's no such ending. The curve spirals, as the paper shows.

**What would kill it:** an ending at e = 0.45 with a size below 6.00, or no throat at all, or a throat ending at e = 0.5.

### How that went, 27 December 2026

**The endless throat is there, but we got its size wrong.** NUMERICAL. The agent wasn't told our prediction. It matched the paper's curves to the thickness of a line first. [Its report](star-curve-2022/REPORT.md).

| What we said | What it found | Score |
| --- | --- | --- |
| At e = 0.45 the curve ends with an endless throat | It does. Followed until the throat's narrowest measure was 2e-22, in 128-bit arithmetic | **Right** |
| Its size is at least 6.00 | 7.3478 | **Right** |
| Its size is within 2% of 6.00 | It's 22% bigger | **FALSE** |
| At e = 0.5, no throat of this kind | The star grows without limit instead | **Right** |
| At e = 0.4, a spiral and no throat | The published curve does spiral. But a *separate* family of stars, which the paper doesn't show, ends in a throat of size 3.69 | **Half wrong** |

**Why the paper's curve seems to stop (ARGUED).** The solutions turn back towards a weaker star at that point. If you step the star's central strength upwards, as the plotted points suggest, you can't follow it round. The paper doesn't say how it stepped, so this is our reading. The part that's plotted is fine, and we matched it.

**Why the size was off.** Our smallest size only says when the throat becomes unstable. A star's throat can be bigger, and this one is. The agent found what fixes it: far down the throat the particle can fade quickly or slowly, and the slow way has to be cancelled exactly for the solution to join up outside. Only one size does that. With no number fitted, this predicts three growth rates, and all three match to about 0.1% (the reason is ARGUED, the match NUMERICAL).

**The best part: the large black hole line turns up again.** As the charge rises, the throat grows: 4.5, 5.1, 6.0, 7.3, 8.6, 11.1 (corrected below to 11.25). Above a certain charge there's no throat at all. The agent put the switch at e² ÷ alpha = 13/6 (CONJECTURE). In our units that's *exactly* our large black hole line, q² = 2Δ(Δ − 3) + 3 = 39 at Δ = 6, and nobody had told it about that. So the line seems to matter for a particle that interacts with itself too, in round stars. The runs place the switch between e = 0.46 and 0.47, and the line is at 0.4655.

**The lower end of the range moves.** Here throats start at e = 0.42, which is 0.94 of the weak gravity charge. So "between the weak gravity charge and the line" is only right for a particle that doesn't interact with itself. ~~The top of the range looks general.~~ **FALSE,** see the referee below. The bottom isn't general either.

### What the referee found, 27 December 2026

A fresh agent wrote its own code from the paper's equations, with a different method, and tried to break all this. [Its report](star-curve-2022/referee/REPORT.md). NUMERICAL unless marked.

- **The endless throat holds up.** At e = 0.45 it gets a size of 7.347753, the same as ours. So do the endless growth at e = 0.5 and 1, and the separate family at e = 0.4.
- **One of our sizes was wrong.** At e = 0.46 it's 11.25, not 11.06. Close to the line the size settles very slowly, and our run stopped too early. Also 8.61, not 8.60.
- **The line is confirmed for this model.** Throats were followed to size 609, right up to 13/6. At e = 0.465 there's a throat of size 36.8, and at 0.466 and 0.467 there's none. Our six sizes alone could *not* have picked out 13/6. What picks it out is the particle becoming unstable in an endlessly large throat (ARGUED).
- **But the line isn't a general rule.** Turn up the particle's pull on itself and the throats stop *below* the line: at 2.1635 when alpha is 0.12, and 2.1348 when it's 0.15, against 13/6 = 2.1667. The change comes at about alpha = 0.107, and the paper used 0.1, so the match was partly luck. (These runs used only the star's core, on one grid.)
- **The lower switch** is between e = 0.4186 and 0.4187.
- **The paper's plotted particle number** really is off, by up to about 9%, and it's off with no charge too. No convention we tried explains it. We can't tell why. It doesn't change what the paper concludes about spirals.

**What we can now say.** For a particle with no pull on itself, or a weak enough one, the large black hole line marks where the throats stop. With a stronger pull they stop sooner. We haven't searched for whether this condition is already in print for these stars.
