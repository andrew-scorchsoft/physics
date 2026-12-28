# Referee report: Gravity 32, "How much charge keeps a driven universe smooth?"

27 December 2026. One AI agent, not a specialist, not the author. Repository not edited. %CLOSE% ignored.

## Verdict

**Major wording changes, no change to the main numbers.** No headline claim fails outright. One headline number is stated above its evidence: "throats still form at 1.126" is not something the full solutions show. The formulas, tables and figures are otherwise right.

| Headline | Verdict |
|---|---|
| Delta = 2, n = 8 peaks at 0.982 | Stands. Matches the three reports |
| 0.987 for the best field | Stands as "best found". The front page turns it into a statement about light particles in general |
| Delta = 6 and 7 pass 1 by 0.2% | Stands. Two codes, as stated |
| Delta = 8 ends in throats, 1.005 to 1.12 | Stands. 1.10 and 1.12 are extrapolated |
| Delta = 8 needs "between 1.126 and 1.139" | Conjecture label right, but the text's "we also know that throats still form at 1.126" is FALSE as a description of the evidence |

## Required changes, most important first

**R1. The 1.126 (section 4).**
- Now: "We also know that throats still form at 1.126."
- The full solutions stop at 1.12 (and that ending is extrapolated). 1.126 comes from the referee's rule applied to bare hovering holes of radius 3: one code, and the rule is labelled ARGUED (heavy/referee/REPORT.md, last section).
- Use: "Our full solutions still head for a throat at 1.12, and carry on at 1.15. The referee's rule, applied to bare holes, puts a throat at 1.126 too. That comes from one program and an argument, not from full solutions."
- Front-page table, now "between 1.126 and 1.139 (conjecture)". Use: "between 1.12 and 1.15 in our runs; we think 1.126 to 1.139 (conjecture)". Same point in open question 5.

**R2. "So this ending is a horizon, not an exposed singularity" (section 4) leaves out tidal forces.**
- The throats referee asked for this caveat and the notes adopted it. The paper dropped it. It's the first thing the 2017 authors would say: 2210.02473 (opened) says of these very objects that "these 'hovering' black holes also have diverging tidal forces on their horizon".
- Use: "Curvature scalars stay finite, so nothing blows up in the usual measures. But tidal forces, which stretch a falling body, probably grow without limit at this horizon, as they do for bare hovering holes [Horowitz, Kolanowski and Santos, arXiv:2210.02473]. So the ending looks like a horizon, but not a perfectly smooth one." Add the reference.
- In section 6, "Where our families end or turn back, the curvature is finite" becomes "... curvature scalars are finite".

**R3. The front-page table doesn't compare like with like.**
- Rows 1 to 3 are heights of the first peak. Row 4 is where endings are thought to stop at strong fields. For Delta = 6 the same strong-field test already fails at exactly 1 (throat near a = 13.95 for the 2017 field), and it could reach q_L = 1.041.
- Add under the table: "The first three rows give the height of the first peak. The last gives the charge at which endings seem to stop at very strong fields. For Delta = 6, strong fields may push the charge needed up to about 1.04."

**R4. Front page: "So light particles need slightly less than the weak gravity charge. Heavy ones need more, because a second condition takes over".**
- First half is a statement about fields tried. An untried field could reach 1. Second half: the 0.2% overshoot at the first peak (Delta = 6, 7) isn't explained by the large black hole condition anywhere in the paper; only the strong-field endings are tied to it.
- Use: "So for every field we tried, light particles need slightly less than the weak gravity charge. Heavy ones need more. At strong fields that seems to be because a second condition takes over: the one that makes a large black hole unstable."

**R5. A black hole does exist there, and the paper doesn't say so.**
- Now (section 6): "A black hole might form and hide everything, as Ref. [1] says could happen below q_W."
- hover/REPORT.md built static hovering holes, with and without the scalar, at Delta = 8 and exactly q_W just past the turning point (with scalar: a = 7.256 to 7.87). One program, not refereed, coldest ones rough. A specialist will ask at once. Leaving it out makes the result look stronger than it is.
- Use: "A black hole might form and hide everything, as Ref. [1] says could happen below q_W. For Delta = 8 at q_W, one unrefereed program of ours found static black holes, with the scalar around them, just past the point where the smooth family turns back. We don't know whether one would form."

**R5b. Result 2 needs one more sentence.** The heavy peaks (1/r^8: a = 7.60 at Delta = 6, 7.38 at Delta = 7) sit below the published largest strength without the scalar, 7.97. So a smooth static solution, the one with no scalar, still exists there. It should be unstable, but nobody tested that.
- Add after Result 2: "At these peaks a smooth solution without the scalar still exists. We expect it to be unstable, but haven't tested it. So this is about the family with the scalar, not about every smooth solution."

**R6. "We wrote these down first, two of them read by eye between computed points."** Wrong on three counts (PREDICTION-THROATS.md).
- Three were read between points (1.005, 1.01, 1.05). The number committed at 1.05 was 0.863, not 0.8621. And at 1.02 an unsettled full value, 0.7045, was already known.
- Use: "We wrote predictions down first: 0.6215, 0.642, 0.663, 0.7067 and 0.863. Three were read between computed points, and at 1.02 we'd already seen an unsettled value of 0.7045. The full solutions then gave 0.6215, 0.6420, 0.6629, 0.7067 and 0.8621. Solved properly, the round problem gives 0.6215, 0.6420, 0.6630, 0.7067 and 0.8621."

**R7. The definition of critical charge doesn't work as written.**
- Now: "For each a, the critical charge q_c(a) is the lowest charge on the family of static solutions that starts where the scalar first switches on. If q is above q_c(a) at every a, the field can be turned up as far as you like along smooth static solutions."
- At weak fields the lowest charge with a scalar is just where it switches on, and that is far above q_W (Fig. 8 of Ref. [1]: about 4 q_W near a = 1.6). So the "largest value of q_c(a)" would not be q_W. It also doesn't say what q_c means at a throat. And "as far as you like" is more than a numerical run can show.
- Use: "Take all the static solutions with a scalar that are joined to the place where it first switches on. At a fixed strength a, lower the charge. At weak fields the scalar just fades away, which is harmless, because the solution without it is still there. At stronger fields the solutions stop, by turning back or by ending in a throat. That charge is the critical charge q_c(a). In every run with q above the highest q_c we found, the solutions carried on as far as we followed them." Then keep the sentence that defines "peak".

**R8. "The 2017 claim is about every edge field" (section 2), and the 1/r column.**
- Ref. [1] takes profiles that vanish "faster than 1/r". The 1/r field is outside its claim, and its horizon is different.
- Use: "The 2017 claim is about edge fields that fade faster than 1/r, so one shape isn't enough." After the table: "The 1/r field falls outside the 2017 claim. We include it for comparison."
- Also "This table comes from one program" isn't true of 1/r^8. Use "Apart from 1/r^8, this table comes from one program."

**R9. "All the programs solve the Einstein-DeTurck equations" (section 7).** FALSE: the round-throat, 2012 and 2022 star programs solve ordinary differential equations by shooting, collocation or relaxation.
- Use: "All the programs for edge fields solve the Einstein-DeTurck equations with Newton's method ... The round problems use simpler equations and other methods."

**R10. Earlier work described loosely (section 8).**
- "Charged stars that end inside an extremal throat are known in this kind of universe [16, 17, 18]." 1309.2911 has rotating, *uncharged* stars in three dimensions. 1301.2452 is five-dimensional, and its example has a node. 2610.27246 is four-dimensional but only gets close, and says it hasn't resolved whether the gap closes. Use: "Stars that end, or nearly end, inside an extremal throat are known in related set-ups: five dimensions [16], rotating stars in three [17], and stars with a self-interaction in four [12, 18]."
- "Refs. [19, 20] have critical charges above which a branch has no upper limit." In 1112.3979 an unlimited branch exists at *every* charge; below q_c it just isn't joined to empty space. Use: "... have critical charges that decide whether stars can grow without limit, and whether those stars are joined to empty space."
- "Nakayama and Nomura noted that this asks for more than q_W when the particle is heavy." Their equations are in five dimensions, compared with the flat-space bound at large Delta. Use: "Nakayama and Nomura noted, in five dimensions, that ..." The four-dimensional picture, both lines in one plot, is Fig. 1 of Ref. [4]: credit it.
- "The two charges cross at Delta = 3 + sqrt 6 [6]". The value follows from eq. (4.16) of 2503.05862 with D = 4, which is about supersymmetric states. Write "as follows from Ref. [6]".
- "Ref. [7] finds that the match fails when the scalar interacts with itself." The paper says the charge changes, and that "it is more likely that the weak gravity bound is modified". Use: "Ref. [7] finds a different charge when the scalar interacts with itself, and suggests that the weak gravity bound itself changes."

**R11. It contradicts a published remark and should say so.** Ref. [1] shows full solutions for Delta = 2 only and says "other values of n and Delta have similar conclusions". Add after Result 3: "Ref. [1] shows full solutions only for Delta = 2, and says in passing that other values give similar conclusions. For Delta = 8 ours don't."

**R12. The likely cause fits Ref. [7] better than Ref. [1].** The matching numbers quoted are Ref. [7]'s. Copying Ref. [1]'s own recipe gave 0.977 at a = 9 (as published) but 0.994 at 9.5 (published 0.991), and no grid worked at 10 (light/referee). Add: "The fit to Ref. [1]'s own curve is looser: copying its method, we match it at a = 9, miss by 0.003 at 9.5, and couldn't run it at 10."

**R13. Smaller corrections of fact.**
- "The plotted masses are 1% to 5% below those endings": I get about 2% to 5% from the paper's figure file. Use that.
- "The solution without the scalar survives in at least half the gap": it was followed to 0.9995, which is 49% of the way. Use "about half".
- "apart from tiny throats that never turn up": use "that haven't turned up in any run".
- "Delta = 6 also ends this way at exactly q_W, near a = 13.95": add "by extrapolation; we followed it to 13.73". And "isn't enough" needs "to keep these solutions going".
- "Result 3 ... charges between 1.005 and 1.12": add "at the six charges we ran".
- "Three programs agree on these numbers": two at a = 8.5 and 9.8, three at the rest. The q = 0.985 run from 6.4 to 18 is one program (the others checked 0.99, to 21.8 and 15.6). Say so.
- "within about 2% for the best fields up to Delta = 7": no best-field search was run at Delta = 7. Use "within about 2%, for the best fields we found up to Delta = 6 and for the 1/r^8 field at Delta = 7".
- "nobody seems to have tried" (open question 6): use "we found nobody who has tried".

## Optional

- Say that zero temperature is an exact limit here. A small temperature would cut an endless throat short, and nothing was checked at small temperature.
- Say what happens just below 0.982: at 0.97 the solutions stop at 8.83 and return at 11.30. That's the clearest sign of a peak.
- The published curves flatten near the end (0.9949 then 0.9950 in Ref. [1]). Fairer than "keep rising".
- The two charges also cross at 3 - sqrt 6 = 0.55. "Cross again" or "for heavy particles" would cover it.
- 1901.11096 describes a finite F^2, not curvature, at the turning point. "at finite field strength" is exact.
- The best support for the upper end is the throats referee's flat problem: horizonless solutions at 1.145 and above, none at 1.14 or below (one code). Worth a sentence.
- "hovering above the edge": these holes hover in the interior. "hovering in the middle of the space" is less misleading.
- Layout: Figure 2 is split from its caption, page 2 is half empty.

## What I checked

**Formulas (all correct).** Re-derived with my own symbolic code: the action's field equations against the full Ricci tensor, throat values L2 and E, eq. (2), its large-radius limit q^2 = 2 Delta(Delta-3) + 3, the crossing, the sqrt 2 limit (monotonic for Delta > 1). With x = 1/r^2 and q above q_L the condition is a quadratic with one positive root, so only tiny radii pass (r < 0.079 at Delta = 8): claim holds. q_W = Delta follows from small extremal holes having potential 1 in these units. The action matches eq. (IV.1) of 1709.07880.

**Figure 3.** Recomputed: 0.5967, 0.6173, 0.6386, 0.6842, 0.8540, 1.4344, 2.1365 at 1, 1.005, 1.01, 1.02, 1.05, 1.10, 1.12. Matches the curve and the caption is right. Every plotted point matches the reports. q_L/Delta at 8 is 1.1388.

**Other papers.** All 17 opened, plus 1412.1830 and 2210.02473; the relevant passages were read, not every page. The quote from 1709.07880v3 is exact. "Does not seem to occur" is exact, and about a non-monotonic approach in q. The strong-dilaton suggestion is fair. Both reviews do call the match exact ("one-to-one correspondence", "precisely when the WGC is satisfied"). Figure 4 of 2008.02513 does run to a = 11. Eq. (39) of 1610.03496 is formula (2). 2209.07978 and 1209.2378 are fairly described.

**Independent numerical test.** My own shooting code for the round problem, in proper-distance variables, with no throat formula put in. It could have falsified the radii.

| Case | Mine | Paper or notes |
|---|---|---|
| Delta = 8 at 1, 1.005, 1.01, 1.02, 1.05 | 0.62146, 0.64200, 0.66300, 0.70674, 0.86211 | 0.6215, 0.6420, 0.6630, 0.7067, 0.8621 |
| Delta = 10 at 1.02 | 0.54890 | 0.5489 |
| 2012 stars at 0.58, 0.60: radius | 0.41666, 0.52490 | 0.4167, 0.5249 |
| 2012 stars at 0.58, 0.60: mass | 5.613, 8.141 | 5.613, 8.141 |
| 2012 lower edge | none at 0.5574, present at 0.5578 | 0.5576 |

The lower edge had been left unchecked by the earlier referee. My first scan for it used too narrow a range and showed nothing; the wider scan gave the result above, on a coarse grid of central values.

**One case I could not reproduce: the 2012 star at 0.65 (notes: radius 0.8361, mass 20.05).** Three searches settled on other points (radius 0.346, then no result, then 0.729). The last has nu^2 = -0.34, so it isn't a valid throat, and I think my search locks on to the wrong edge. That neither supports nor contradicts the notes' value. I stopped there. So my check of the 2012 table covers 0.58, 0.60 and the lower edge only.

These tests share the field equations of Ref. [1], so they don't test them.

**Not checked.** I ran no two-dimensional solution, so the peaks, the fold strengths and the ending strengths rest on the reports. I didn't redo any literature search.

**Biggest remaining weakness.** Stability. If the static solutions go unstable before they turn back or end, neither 0.982 nor 1.12 is the charge that matters. The paper says this, and should keep it prominent.
