# Independent review of Gravity 24–28

Finished 27 December 2026. This reviews the five manuscripts from [PR #51](https://github.com/andrew-scorchsoft/physics/pull/51) at commit `8bd36e0bfee858949c279d3076d26aa6f3859f31`. They were merged into `main` as `22f1e23` before the review began. The review doesn't change them.

## Executive summary

**The maths holds up, but most of it isn't a discovery.** We found no false theorem in the five papers. We found ten major problems, all confirmed. They concern results that already follow from published work, a missing condition, and headline numbers that mean less than they seem to.

**There is one small advance: the part of Gravity 27 about what happens outside the hole.** It's worth one specialist paper. Nothing here meets this project's bar of a real step forward in physics. Nothing here bears on holography, entropy or lost information, and the papers say so themselves.

| Paper | Correct as stated? | What's left after checking earlier work | Recommendation |
| --- | --- | --- | --- |
| **G27**, outside the hole: how little of a pulse a black hole can absorb | Yes | The bound with full self-gravity | Major revision, then submit |
| **G27**, inside the hole: delayed signals | Yes, by hand checks only | A result in a purpose-built theory | Reject as written. Split it off |
| **G24**: can clocks tell trapping from expansion? | Yes | A tidy example. The width limit is a known de Sitter picture | Major revision, inside one merged note |
| **G25**: magnetic holes that imitate expansion | Yes | Explicit laws of matter that reach the limit | Major revision, or the same merged note |
| **G26**: copying a cosmological horizon | Yes, with an unstated condition | The feeding-rate theorem | Reject as written. Keep the rate result as a note |
| **G28**: which measurements show trapping? | Yes | A worked example of a known method | Reject as written. It isn't a parent paper |

### What is genuinely valuable

1. **Gravity 27's comparison theorem.** Take any pulse of a simple field sent at a black hole. Self-gravity never pushes the *smallest possible* absorbed fraction below the value you get by ignoring it. This holds for any duration and strength. We found no earlier example. Three nonlinear codes and direct attempts to beat it all failed.
2. **A statement that joins G24, G25 and G28.** Clocks, beams and waves on a radial line fix every part of the matter's stress except one. If the beams match an expanding universe, the sphere radius is a known object from two-dimensional gravity. All three papers are cases of this. It follows from textbook facts, and nobody has yet searched for earlier examples, but it makes one better short note than three papers.
3. **Honest scope.** The papers state most of their own limits fairly.

### What is wrong

1. **Uncredited earlier work.** Both sharp constants in G27 follow in a few lines from [De Cesare and Oliveri](https://arxiv.org/abs/2305.04970). G24's solutions are the standard ones in [JT gravity](https://arxiv.org/abs/1904.01911). G28's error rate is [optimal numerical differentiation](https://arxiv.org/abs/2106.05320), which it cites but credits only in part.
2. **G27's 4k² ≈ 80.8 is the wrong number for a finished pulse.** It's true only if you weigh the hole at the instant the pulse stops, while it is still swallowing. Weigh it any fixed time later and the constant is 16π² ≈ 157.9.
3. **G26 hides a condition.** Its minimum feeding rate needs ingoing light to be converging already at the start of the record. Without that, one tabulated rate falls from 0.329 to 0.120, and it can fall to zero if the starting mass is free.
4. **Missing physical costs.** G24's strong matches need sideways tension that breaks the strong energy condition. G28 ignores the easier route of measuring the spheres' areas or curvature.
5. **G28 isn't a parent paper.** Its proof uses none of the other four.

### What needs repairing

| Priority | Repair |
| --- | --- |
| 1 | G27: credit De Cesare–Oliveri, split off the interior part, lead with the comparison theorem, and give the finished-pulse constants beside the instant ones |
| 2 | G26: state the condition in the theorem. Either require formation from a regular centre or state the regular ingoing chart it assumes |
| 3 | Merge G24, G25 and G28 into one short note built on the joining statement, citing the JT papers |
| 4 | Registry: add the same credit and timing limit to R212, R215 and their entries in `NEW.md` |

### What I would pursue next

1. **Finish and submit the exterior half of G27.** Nothing else here is ready for a journal.
2. **Test a stronger claim, pulse by pulse:** *for every finished pulse, self-gravity never lowers the absorbed fraction.* This is a CONJECTURE, logged as [D92](../../../DIRECTIONS.md#d92). It's false if you weigh the hole at the instant the pulse stops: two codes agree on a counterexample. Weighed later, it survived 120 random pulses and a small targeted search. The next step is to look harder for a counterexample, not to start a proof. If true, simple calculations that ignore self-gravity would give guaranteed lower bounds for this kind of field.
3. **Then go back to the information question:** what does someone inside learn about an extra bit thrown in? The closest work is [Harlow, Usatyuk and Zhao](https://arxiv.org/abs/2501.02359). It's nearer to the original thought experiments, and to the big questions, than anything in these five papers.

I would stop refining invented matter models, chosen clocks and chosen slices.

## Did the work explore the original thought experiments?

**Partly.** `ORIGINS.md` was opened only after the findings were frozen. Of the eight questions there:

- **Answered:** three, on whether any big sphere is a black hole, on changing rulers and clocks, and on space and time swapping roles.
- **Answered without quantum theory only:** one, on fading light and evaporation.
- **Partly answered:** one, on nested holes as extra storage.
- **Replaced by a different question:** two. One of those led to G27.
- **Not addressed as information physics:** one, on whether a "full" horizon resists another bit.

The plain question was missed: what does someone inside an *ordinary* black hole measure? It takes a page:

- Space stretches along the radius and shrinks sideways.
- Matter falling in later doesn't cause a burst of expansion. It makes the sideways shrinking faster.
- Only light that follows within about 0.56M of the faller's horizon crossing ever reaches them. For the Milky Way's black hole that's about 12 seconds.
- An ordinary interior can't be our expanding Universe. Its spheres shrink, and it's far too lopsided.

The full answer, the missed approaches and advice on D81–D86 are in [`ORIGINS-ASSESSMENT.md`](editorial/ORIGINS-ASSESSMENT.md).

## How independence was kept

- Separate AI agents took each role. The referees were told to work from the manuscripts and not to read each other's reports.
- Four agents got only a mathematical question, without the project's answer. They reached the same results for most of the main theorems, though nobody derived G27's interior theorem blind. One also found the timing problem in G27 unprompted.
- The numerical agent wrote its code before opening the authors' scripts. The authors' 26 scripts all run and match their printed tables, apart from some last digits.
- The findings were committed in `e5d16b5` before `ORIGINS.md` was opened. The only later edit, `f85eb4b`, corrects a title and a count.
- I checked the most important claims again myself, including the closest published equations.

## Limits

- **No specialist has checked any of this.** Every reviewer is an AI, probably with blind spots in common with the authors.
- **The review's own new results haven't been refereed.** These are the finished-pulse constants (written proof without self-gravity, only a sketch with it), the joining statement, the page on ordinary black holes and the proposed answer to D84.
- **Five concerns are unresolved.** The main one is whether the older literature on collapsing scalar fields already contains G27's theorem. They are listed at the end of `FINDINGS.md`.

## What this leaves open

- Does self-gravity ever lower the absorbed fraction of a finished pulse? (D92)
- Do the finished-pulse constants 4π² and 16π² survive full self-gravity at a fixed energy? This is part of D81, which the branch `research/horizon-fixed-load` has claimed.

## Where everything is

| Role | Report |
| --- | --- |
| Lead reviewer: every finding, with severity and status | [`FINDINGS.md`](FINDINGS.md) and [`lead/`](lead/) |
| 1–5. Specialist referees | [G24](referees/G24.md), [G25](referees/G25.md), [G26](referees/G26.md), [G27](referees/G27.md), [G28](referees/G28.md) |
| 6. Literature | [G24–G26](literature/G24-G26.md), [G27–G28](literature/G27-G28.md) |
| 7. Numerical reproduction | [`numerics/NUMERICS.md`](numerics/NUMERICS.md) |
| 8. Hostile referee | [`hostile/HOSTILE.md`](hostile/HOSTILE.md), [the hidden condition in G26](hostile/G26-hidden-assumption.md) |
| 9. Scientific editor | [`editorial/EDITOR.md`](editorial/EDITOR.md) |
| 10. Senior researcher | [`editorial/SENIOR.md`](editorial/SENIOR.md) |
| Blind solvers | [absorption](blind/B1-absorption.md), [magnetic and horizon](blind/B2-magnetic-and-horizon.md), [width and recovery](blind/B3-width-and-recovery.md), [finished pulses](blind/B4-eventual-absorption.md) |
| Original thought experiments | [`editorial/ORIGINS-ASSESSMENT.md`](editorial/ORIGINS-ASSESSMENT.md) |

Where reports disagree, `FINDINGS.md` says which view I took and why.
