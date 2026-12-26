# Second referee's report: the map of critical sound caps

26 December 2026. A third AI agent tried to break the map. It wrote its own solver before opening the project's text, code or results, apart from the first 45 lines of `caps.py`, which define the family. No human specialist has checked any of this.

## Verdict

| Claim | Verdict |
| --- | --- |
| Fast caps, 30 numbers | **28 hold** to about 0.002. MS1 is wrong at 2 times saturation (0.546 should be 0.562) and slightly off at 1.5 (0.495 should be 0.497). Cause found |
| "Below the cap, no stable 1.4-sun star sits on a separate second branch" | **FALSE as worded.** It's true only of stars beyond a first branch that already reaches 2 suns |
| A more general equation of state lowers the caps | We found none, in the sense above. The README already calls the caps upper limits for one family. Any summary must too |
| Slow stability rule | Right. It matches Pereira et al. |
| Slow: least Lambda of 34 to 42 at s = 1/3 | Holds: 33.8 to 41.9 |
| Slow: no cap that allows 2 suns closes the loophole | Holds, for five models up to 2 times saturation |
| Nobody has published this map | We found no earlier example, but one close paper is missing (2601.16674) |

Everything here is NUMERICAL.

## Fast caps, from this referee's solver

| Trusted to | WFF1 | AP4 | SLy | MPA1 | MS1 |
| --- | --- | --- | --- | --- | --- |
| 0.75 | 0.314 | 0.312 | 0.312 | 0.312 | 0.302 |
| 0.85 | 0.347 | 0.345 | 0.344 | 0.345 | 0.330 |
| 1 | 0.399 | 0.396 | 0.394 | 0.394 | 0.372 |
| 1.25 | 0.494 | 0.487 | 0.483 | 0.481 | 0.438 |
| 1.5 | 0.599 | 0.589 | 0.581 | 0.574 | **0.497** |
| 2 | 0.857 | 0.834 | 0.816 | 0.783 | **0.562** |

The method is different: follow the stars of exactly 1.4 suns and ask where the zero-frequency wobble first allows a stable one.

**Why MS1 is off.** `caps.py` turns the nuclear fit into 40 straight-line pieces. That's too coarse for a stiff model trusted to high density. With 160 pieces, the project's own code gives 0.5615. So "good to about 0.0005" is wrong for MS1.

## What broke: a small jump at low density

The map assumes the first branch reaches 2 suns before the jump. If the jump comes at the trusted density instead, the first branch can end very light and the far side can carry both 1.4 and 2 suns.

- **Plain example.** SLy to saturation, s = 0.36, jump 0.56 of the energy density there. The first branch ends at 0.1604 suns, mass falls to 0.1603, then rises to 2.09. The 1.4-sun star is stable, with R = 12.3 km and Lambda = 498. The project's `independent.py` gives the same fall and the same Lambda.
- **It happens at s = 1/3 too**, for all five models at saturation. The clearest is MS1: 0.5335 falls to 0.5329, then rises to 2.013, with Lambda(1.4) = 556.
- **The project's own floor stars are examples.** The 470 star at s = 1/3 and the 59 star at s = 1 both need a jump above Seidov's limit, so both sit on separate branches.
- **Least cap for this route,** jump at the trusted density and exactly at Seidov's limit: 0.32 to 0.33 at saturation, 0.38 to 0.40 at 1.25 times, 0.45 to 0.48 at 1.5 times. At 2 times it's 0.66, or 0.59 for MS1, which isn't lower than MS1's cap.

**What it doesn't break.** These are ordinary-sized stars, and none beat the one-jump floor. The floor of 470 stands. So does the map, if "loophole" means a 1.4-sun star denser than the first branch's 2-sun star. When both branches must hold a 1.4-sun star and only the far one reaches 2 suns, the far side tops out at 1.98 suns or less at the claimed caps, so that route is no cheaper on our grid.

## Trying to beat the caps with other matter

- **One defect at a time.** At the critical cap we put a soft slice (5% to 95% softer) or an extra jump (1% to 80% of the local energy density) at 9 places before the big jump and 8 after. About 780 cases over six model and density pairs. None gave a stable 1.4-sun star below the cap.
- **General search.** Up to three pieces of any slope up to the cap on each side, with jumps between them. When it settled on a sensible star, it returned to stiffest matter and one jump, and never beat the cap. **But it failed its control:** from random starts it missed the known branch at s = 0.41. So it's weak evidence.
- An early scan of our own had too few steps outside a tiny core and gave false gaps. We threw it away.

## Slow phase changes

Pereira, Flores & Lugones, [1706.09371](https://arxiv.org/abs/1706.09371), Sec. 5: for slow changes the displacement and the pressure change are both continuous (Eq. 26 and the text after it). For rapid ones, the displacement minus the pressure change over the pressure gradient is continuous (from Eq. 30). Both match the project's rules, and ours.

- The lowest squared frequency is positive just inside the end of the slow branch and negative just beyond it.
- Least Lambda at s = 1/3 for trust from 0.75 to 1.5: 33.8 (MS1, 0.75) to 41.9 (MS1, 1.5). MS1 at 2 gives 41.5. SLy at saturation gives 37.9 and 9.77 km.
- A slow-stable 1.4-sun star appeared at the least cap for 2 suns in all 30 cases, and at nine caps up to s = 1 in each of 20.
- These stars hang from the end of the first branch. They aren't a separate branch.

## Papers opened

- **Alford et al., 1501.07902, Sec. II.** Quoted fairly: disconnected branches "are excluded" for squared sound speed up to 1/3, for two nuclear models. Missing: they add that extremely stiff nuclear matter (DD2-EV) shrinks the excluded region, "allowing disconnected branches".
- **Essick, 2405.05395, Sec. 5 and Fig. 3.** Quoted fairly. The loophole is his.
- **Drischler et al., 2009.06441.** Quoted fairly. They map the heaviest mass against sound speed and matching density, and mostly avoid jumps. That's the nearest map without twin stars, and deserves a sentence.
- **MISSING: "Constraining Twin-Star Existence in Four-Parameter Maxwell Equation of State", [2601.16674](https://arxiv.org/abs/2601.16674), Sec. III and Table I.** They map where twin stars exist for given transition energy density and quark sound speed, with a free hadronic side. No case with squared sound speed up to about 0.55 met their observational limits. They skip light transitions and very deep minima, and give no critical cap against trusted density.
- **Also close: Christian & Schaffner-Bielich, [2011.01001](https://arxiv.org/abs/2011.01001).** Twin stars with a 0.1-sun mass gap, over 2 suns and GW170817 need c_QM of at least 0.8, in their models.
- Fixed sound speeds only, so not the map: [1302.4732](https://arxiv.org/abs/1302.4732), [1707.07524](https://arxiv.org/abs/1707.07524), [2606.02593](https://arxiv.org/abs/2606.02593).

**We found no earlier example** of critical sound speed against trusted density for twin stars. Searched 26 December 2026: six web searches; nine arXiv abstract searches, newest first, on twin stars, third family, second branch, slow conversion, constant sound speed and tidal minimum; and Semantic Scholar's citing lists for Essick (3) and Drischler (82). Its list for Alford and INSPIRE's citation search failed, so citing papers are only partly covered.

## Required changes

1. **Map, opening paragraph.** Replace with: "The loophole here means a 1.4-sun star denser than the 2-sun star of the first branch. Below the cap in the table, we found none if phase changes are fast. NUMERICAL, for one family of matter, so every fast figure is an upper limit on the true critical cap. Separate branches of ordinary-sized 1.4-sun stars do exist at lower caps, about 0.33 with nuclear matter trusted to saturation. There the jump comes early, the first branch ends light, and the far side carries the 2 suns. They don't beat the one-jump floor."
2. **Claim 5.** Replace the first sentence with: "Same, at s = 1/3 and fast phase changes: beyond a first branch that reaches 2 suns, second branches exist below about 0.48 suns and near 2 (1.98 to 2.03 where separate), and none we found contains 1.4. If the jump comes earlier, a separate branch can hold 1.4 suns, and the star at the 470 floor is on one."
3. **Claim 6.** Replace the first sentence with: "The map above: with fast phase changes, a 1.4-sun star denser than the first branch's 2-sun star appears at s of 0.394 (SLy trusted to saturation) or 0.582 (1.5 times)."
4. **Floor table.** Rename "One jump" to "Jump before 2 suns" and "Second branch" to "Jump at the 2-sun star". Both kinds can be second branches.
5. **MS1.** Change 0.495 to 0.497 and 0.546 to 0.562, and MPA1 at 2 times from 0.781 to 0.783. Rerun `caps.py` with at least 160 nuclear points, and update the CSV files. Keep the old MS1 figure in "What we said first, and got wrong".
6. **Precision.** Replace the first sentence with: "The solver and the root-finding are good to about 0.002. An earlier 40-point nuclear table put MS1 at 2 times saturation 0.016 too low."
7. **Known already.** Add 2601.16674 and 2011.01001 as described above.
8. **"It predicts something".** Replace "would remove the last excuse" with "would rule out slow phase changes as the excuse too, leaving fast sound or wrong nuclear matter".
9. **Any summary of the map** must say "in one family of matter" and "beyond a first branch that reaches 2 suns".

## Optional changes

- Add Alford et al.'s remark on very stiff nuclear matter, and a sentence on Drischler et al.'s map.
- Link the nuclear fits: Read et al., [0812.2163](https://arxiv.org/abs/0812.2163). The number 0812.2955 in this referee's brief is an unrelated paper on metals. The repo has it right.
- Say that slow-stable stars are attached to the first branch.
- Replace "three small changes" in the family check with the 780 defects above.
- Update LOG item 24: the other four models and the slow column have now been checked.

## Is prediction.toml sound?

Yes. The kill test on paper is clear, it admits that nothing in the sky can break the either-or statement, and it credits the earlier versions. The early-jump stars don't break it: at s = 1/3 their Lambda is 469 or more. One required edit in `because`: "The fast floor needs nuclear matter trusted to 0.81 to 0.86 of saturation, in five nuclear models and one family of matter." We didn't recheck the 463 to 512 range, the 540, or the GW170817 fit.

## Is a short note justified?

Yes, once the required changes are in, as a numerical map for one family and not as a bound. The loophole is Essick's and the 1/3 exclusion is mostly Alford et al.'s. What's left is the map and the fast against slow contrast. Before a journal, it needs real nuclear tables with their own crusts, a general search that passes its control, and a specialist.

## Check it

From `scripts/`, each under three minutes: `referee2_slow.py` (slow stars and their frequency), `referee2_crit.py 1` and `referee2_crit.py 0` (caps, fast and slow), `referee2_third.py`, `referee2_lowcheck.py` and `referee2_floor.py` (early jumps), `referee2_lowcap.py A SLy 1` or `B SLy 1`, `referee2_defect.py SLy 1`, `referee2_general.py SLy 1 .39 2 2 0`. The solver is `referee2_star.cpp`, wrapped by `referee2_eos.py`. It needs g++, NumPy and SciPy.
