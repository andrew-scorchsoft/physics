# Light particles: does the charge that matters really head for the weak gravity charge?

**27 December 2026. NUMERICAL. Three separately written codes agree to about four figures, and three published curves disagree with them.** The third code is a referee's, who was told both sides' numbers and asked to find out who's right. It backs ours and finds a likely cause for the published ones. No specialist has checked it. [First agent's report](REPORT.md). [The second code](../heavy/repeat/REPORT.md#light-scalar-check). [The referee](referee/REPORT.md).

**In one sentence:** for this particle and this edge field, the family of static solutions with no hovering black hole ends at a charge that peaks at 0.982 of the weak gravity charge, near strength 9.8, and has fallen to 0.960 by strength 12.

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

## Why the published curves differ: a likely cause

The referee wrote a new code that uses the 2017 paper's own coordinates and method. NUMERICAL.

- **Those coordinates nearly break down.** From about strength 9, they squeeze a stretch of space into an ever thinner strip. Space itself stays smooth there. A solver that can't resolve the strip reports a curvature that runs away, which looks just like a singularity.
- **The false runaway lands on a published curve.** It appears at charges of about 0.975, 0.985 and 0.992 for strengths 9, 9.5 and 10. The curve in 2008.02513 reads 0.976, 0.985 and 0.992. By strength 11 it appears at the weak gravity charge itself, so it also climbs towards 1.
- **In better coordinates it goes away.** At strength 10 and 0.985 of the weak gravity charge, the solution is smooth, and the same on four grids and with two choices of coordinates.
- **For the 2017 paper itself it's less certain.** Its method, copied on several grids, gives about 0.977 at strength 9, as published, and 0.994 at 9.5, where the paper has 0.991. None of the referee's grids worked at strength 10. We haven't seen anybody's code, so this stays "a likely cause".

## What's still wrong, or weak

- **Not every field shape has been tried.** A search over many shapes stalled at 0.987, [below](#how-that-went-27-december-2026). A search isn't a proof.
- **The published curvature at strength 8.5 is very likely explained.** We get 765 and the paper's figure reads 407. [Their curve comes out](../curvature-check/README.md) if the field equations used for the curvature keep the particle's settings from the paper's first version. We haven't seen their code. It doesn't explain the difference at stronger fields.
- **A static solution isn't the whole story.** Turning the field up slowly at 0.97 still runs into the gap between 8.83 and 11.30. So the paper's main worry, that something goes wrong below the limit, still holds there. [A later test](../stability/README.md) found no growing disturbance before the family turns back. We haven't followed anything through time.
- **It contradicts a published sentence.** [1901.11096](https://arxiv.org/abs/1901.11096), by two of the 2017 authors, finds solutions that turn back at finite curvature in a different theory. It then says this "does not seem to occur" in ours. In our runs it does. We found nobody else reporting that, or a peak below the weak gravity charge. [What the search covered](../PRIOR-WORK-NEW-POINTS.md).
- **The follow-up papers aren't an independent check of the coordinates.** All the ones we opened keep the 2017 choice, so they'd share the problem. But the same is true of us: we haven't yet shown it on the grids they really used.
- **A turning point isn't a singularity.** The curvature is finite where our solutions turn back. What happens after that is unknown.
- **Hovering black holes** might form and keep things hidden, as the 2017 paper itself says. For this particle at the weak gravity charge, [every bare one tested is unstable](../hover/curve/REPORT.md#test-charged-scalar), so it would have to be one with particles around it. Nobody has built those for light particles here.
- **Very strong fields.** That the charge keeps falling is ARGUED. We've followed the turning points to strength 12 on several codes, and 14 on one.
- **Our first idea for the cause failed.** We thought that extending a straight line to infinite curvature might explain it. With our numbers it gives an answer that's too low.

## What it means

For this field, the charge that matters is 0.982 times the weak gravity charge. The published evidence for an exact match was this case, so that evidence goes away. It doesn't show that either idea about gravity is wrong. Three other edge fields peak within 0.004 of it, [below](#how-it-did-27-december-2026). For a field fading as 1/r, [an earlier run](../full/REPORT.md) gave about 0.89, and a careful repeat gives [0.8972](#how-that-went-27-december-2026). We then asked whether the weak gravity charge is the highest peak that any shape can reach. For this particle it looks as if it isn't: a search over many shapes stalled at 0.987. Heavy particles miss on the other side.

**What would kill it:** an independent code that finds no smooth solution at strength 10 and 0.985 times the weak gravity charge. **The first try, 27 December 2026: it found one,** on three grids and in two coordinate systems. **The second try, the same day: the referee's code found it too.**

## Prediction: other edge fields (half wrong)

Committed on 27 December 2026, before any of these runs. CONJECTURE. Still Δ = 2:
- For fields that fade as 1/r⁴ and 1/r², the curve also rises, peaks and falls.
- The peak gets lower as the field gets broader: below 0.982 for 1/r⁴, and lower again for 1/r², but above 0.89.

**What would kill it:** a peak that's the same for every shape, or a curve that reaches 1.

### How it did, 27 December 2026

NUMERICAL, one code. The agent wasn't told what we expected. [Its report](REPORT.md#other-edge-fields-delta--2-t--0).

| Edge field fades as | Highest charge needed (1 = weak gravity charge) | At strength |
| --- | --- | --- |
| 1/r² | 0.9855 | 3.55 |
| 1/r⁴ | 0.9841 | 6.30 |
| 1/r⁸ | 0.9822 | 9.78 |
| 1/r¹² | 0.9816 | 12.34 |

- **The shape of the curve: right.** It rises, peaks below 1 and falls for 1/r⁴ and 1/r². For 1/r¹² only the top was mapped.
- **The height: FALSE.** We said the peak would get lower as the field gets broader. It gets slightly *higher*. Each top is the same on three grids.
- **What we'd got wrong.** We were reading a trend from our earlier 0.89 for a 1/r field. That number doesn't fit this trend. Either 1/r really is a special case, or 0.89 is wrong. It came from an older code and from extending a straight line, so it needs redoing.
- **What's striking** is how little the peak moves: 0.982 to 0.986, while the strength changes by more than three times.

## Next prediction: does anything reach the weak gravity charge?

Committed on 27 December 2026, before any of these runs. CONJECTURE.

There seem to be two separate humps in the charge needed. The first is near the weak gravity charge, just after the bare solutions run out. The second, for heavy particles only, climbs to the large black hole line. This is about the first one.

1. **For Δ = 2, no shape of edge field pushes the first hump to 1.** That includes rings, flat tops and fields that fade as 1/r¹·⁵.
2. **The hump's height depends on the particle, and 1 isn't special.** Our heavy runs already say it's below 1 at Δ = 6, above 1 at Δ = 7, and between 1.003 and 1.005 at Δ = 8, for 1/r⁸. So at Δ = 4 it should lie between 0.982 and 1.
3. **For a 1/r field at Δ = 2,** done properly, the old 0.89 moves by more than 0.02. This one is close to a guess.

**What would kill it:** a shape that reaches 1 at Δ = 2 kills the first. Then the weak gravity charge could still be the exact limit for light particles, once every shape is allowed. A hump at Δ = 4 outside that range kills the second.

### How that went, 27 December 2026

NUMERICAL, one code. The agent wasn't shown the prediction. [Its report](REPORT.md#pushing-the-top-higher-n--1-and-larger-delta).

**1. Does any shape reach 1 at Δ = 2? None found, as predicted.** The agent let the edge field change shape step by step, always moving towards a higher charge. It used up to 18 bumps, positive or negative, so rings, holes and outer bumps were all allowed. Three very different starts stalled at almost the same height:

| Started from | Charge at the start | Charge at the end |
| --- | --- | --- |
| A single bump, 1/r⁴ | 0.98405 | **0.98704** |
| A ring | 0.97845 | 0.98688 |
| Two bumps | 0.95711 | 0.98699 |

- The best one is the same on three grids. [Its exact shape](runs/top-search/best-field.json).
- **So the ceiling seems to be about 0.987, not 1** (CONJECTURE). A search that stalls isn't a proof. A separate higher peak could have been missed, and only fields that are the same all the way round were tried.
- For fields fading as 1/r¹·⁵, the peak is 0.9802.

**2. Does the height depend on the particle? Yes, as predicted so far.** For a 1/r⁸ field, on three grids each:

| Particle (Δ) | 2 | 4 | 5 | 6 |
| --- | --- | --- | --- | --- |
| Peak (1 = weak gravity charge) | 0.9822 | 0.98566 | 0.99513 | 0.99990 |

- It should pass 1 just above Δ = 6. We predicted above 1 at Δ = 7, and that hasn't been run.
- Δ = 6 misses by one part in ten thousand. Nothing makes the climb stop at 1, so that looks like a coincidence.

**3. Does the 1/r figure move from 0.89 by more than 0.02? FALSE.** Done properly, it's **0.8972**, at strength 0.933, on three grids. The old number was right. The trend with broader fields turns over somewhere between 1/r⁴ and 1/r¹·⁵, and we'd wrongly blamed the number that didn't fit.

## Next prediction: the best field for heavier particles

**Committed on 27 December 2026, before any of these runs.** CONJECTURE. At Δ = 2, choosing the best edge field raised the peak by 0.0048. So the same search should do something more important for Δ = 5 and 6.

1. **At Δ = 6, a better field pushes the peak past 1,** by at least 0.001.
2. **At Δ = 4 it stays below 1.** The gap there is 0.014, about three times what the search gained at Δ = 2.
3. **At Δ = 5 it's too close to call.** The gap is 0.0049. We make no prediction.
4. **At Δ = 7 with the plain 1/r⁸ field, the peak is above 1.** Same as before.

**Why it matters.** Our reason for heavy particles failing is the large black hole rule, which only asks for more than the weak gravity charge above Δ = 5.45. A peak above 1 at Δ = 5 would mean the weak gravity charge can fall short there too, for some fields. Then our rule would be missing something.

**What would kill it:** a search at Δ = 6 that stalls below 1. Then 1 might be a real ceiling after all, and our heavy results near it would need another look.

### How the heavier-particle test went, 27 December 2026

**All three predictions we made came out right, but only two were real tests.** The Δ = 7 one was nearly certain already: our separate heavy-particle code had seen that branch turn back at the weak gravity charge, and we should have said so. The agent wasn't told any of them. NUMERICAL, one code, three grids for each peak unless we say so. No specialist has checked it. [Report](REPORT.md) (last section), [logs and best fields](runs/heavier-climb).

| Δ | Edge field | Peak, as a share of the weak gravity charge | Prediction |
| --- | --- | --- | --- |
| 4 | best found | 0.98990, nearly stalled | Stays below 1: **right so far** |
| 5 | best found | 0.99795, stalled | None made |
| 5 | second search, from 1/r⁴ | 0.99776, still creeping up when stopped (one grid) | None made |
| 6 | plain 1/r⁸ | 0.99990 | |
| 6 | best found | **1.00178**, stalled | Past 1 by at least 0.001: **right** |
| 7 | plain 1/r⁸ | **1.00218** | Above 1: **right**, but expected |

- **One isn't a ceiling.** The peak passes it somewhere between Δ = 5 and 6 with the best fields found. Nothing in between was run.
- **It fits the large black hole rule,** which only asks for more than the weak gravity charge above Δ = 5.45. Below that, nothing we found goes over 1. That's support, not proof: the searches are local, so a better field at Δ = 5 could have been missed, and 0.998 leaves little room.
- **The better fields** have a weak, wide tail, about 2% of the peak height at five times the core's size. At Δ = 6 a field that is positive everywhere already gives 1.00145.

**What happens at exactly the weak gravity charge** (Δ = 6, a field from partway up the search, with strength measured against that field's own peak):

- The solutions with the particle, followed up from where they begin, turn back at 0.9917. A second family exists above 1.0077.
- **In the gap between, about 1.6% wide, we found no static solution with the particle.** The branches we could follow all lead away from it. That there are none is only a CONJECTURE, because a family joined to neither would have been missed.
- **We can't say that nothing smooth exists there.** The solution without the particle is still there up to at least 0.9995, about half the gap. It should be unstable (ARGUED), and nobody tested that inside the gap.

**Has a second code seen it?** Yes, for both peaks above 1. The [separate heavy-particle code](../heavy/repeat/REPORT.md) was written from scratch by an agent who hasn't seen this one or its numbers. We gave it the Δ = 6 field and nothing else. NUMERICAL.

| Δ | Edge field | First code | Second code |
| --- | --- | --- | --- |
| 6 | best found | 1.001785 | **1.001784** ± 0.000005 |
| 7 | plain 1/r⁸ | 1.002178 | **1.002184** ± 0.000005 |

- **The overshoot is tiny, but it's real in these equations.** The two codes agree at least 300 times more closely than the size of the overshoot. The second also found both peaks again in a different coordinate system.
- **At exactly the weak gravity charge, the Δ = 6 branch turns back,** at 0.9912 of the peak field's strength. The plain 1/r⁸ field at Δ = 6 gets past that point. So whether the branch turns back there depends on the shape of the edge field. But getting past isn't the end of it: with the plain field it [runs into an endless throat](../heavy/repeat/REPORT.md) later, near strength 14. So for Δ = 6 the weak gravity charge isn't enough for either field.
- **What wasn't blind:** the second agent already knew from its own earlier work that the Δ = 7 branch turns back. The height was blind.
- **The peaks at Δ = 4 and 5 still rest on one code.**
