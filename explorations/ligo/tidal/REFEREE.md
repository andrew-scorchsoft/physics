# Referee's report on the least squeezable star

26 December 2026. A second AI agent tried to break the five claims. It wrote its own solver, stability tests and one-jump floors before opening this folder's README or scripts. No human specialist has checked either side.

## Verdict

| Claim | Verdict | Referee's numbers |
| --- | --- | --- |
| 1. Least Lambda of any stable star | Holds | 2.1739, 8.5427 and 22.9199 at s = 1, 1/2 and 1/3 |
| 2. The published floor of 59 fails | Holds, but the loophole is Essick's | 2.66 at s = 1 with SLy matter to saturation; 17.2 at s = 1/2; 2.21 in one try with no nuclear input, so 2.17 is a fair limit |
| 3. The floor of 470 survives at s = 1/3 | Holds only for fast phase changes. Three statements need fixing | 469 (fast), **41 (slow)** |
| 4. A star under 0.9 suns can have Lambda near 2.5 | Holds | 2.51 at 0.9 suns, SLy to 1.1 times saturation |
| 5. GW170817 is a hint, not an exclusion | Holds | 0.20 to 0.23 (low spin), 0.15 to 0.23 (high spin) |

All results are NUMERICAL. The floors stay CONJECTURE.

## What broke

**1. Slow phase changes remove the 470 floor.** If matter changes phase slowly compared with the star's wobble, some stars past the turning point stay stable. At s = 1/3, with SLy matter to saturation and a 2-sun first branch, a 1.4-sun star has Lambda = 41.5 and a radius of 9.8 km. Two tests agree: a count of unstable modes, and the lowest squared frequency from a finite-element version of the radial wobble equation (positive). So "phase transitions can't be the excuse" is FALSE without the word "fast". Claim 1's floor did survive: a search over slow-stable stars of any mass found nothing under 22.93 or 2.174.

**2. "Second branches exist only below 0.48 suns" is FALSE.** Heavy ones exist too. At s = 1/3, with the jump at the 2.0-sun star, a jump of 60 MeV/fm3 gives a stable second branch from 2.03 to 2.29 suns. The gap runs from about 0.48 to 1.96 suns, and 1.4 sits inside it. The floor isn't affected.

**3. The critical caps are too high.** The branch is very narrow at threshold, and `critical.py` steps over it.

| Nuclear matter trusted to | README | Referee |
| --- | --- | --- |
| 0.75 x saturation | 0.33 | 0.31 |
| 1 x | 0.41 | 0.395 |
| 1.5 x | 0.63 | 0.58 |

At s = 0.405 (trust to 1 x, jump 579 MeV/fm3) the mass rises from 1.3992 to 1.4033 suns. At s = 0.60 (1.5 x, jump 835) it rises from 1.3988 to 1.4024. The finite-element frequency changes from unstable to stable and back in both. These are upper limits on the true critical cap, since only one family was scanned.

## What was tried against claim 3 and failed

- **1.4-sun star denser than the 2-sun star.** Two free segments below the 2-sun star and three above, so up to three branches. Differential evolution, two seeds, at s = 1/3. The best later branch nearest 1.4 suns sat at 1.96. The optimum was always the simple case: stiffest matter everywhere and one jump. The same search found the loophole at s = 0.5 and at 0.75 times saturation with s = 1/3, so it can find one when it's there.
- **1.4-sun star less dense than the 2-sun star**, so a second or third branch supplies the 2 suns. Four free segments: 469.7. General searches gave 468.9 twice. At s = 1 this order gives 59.2, so Zhao and Lattimer's number holds for it.
- **Nuclear pressure at saturation** times 0.6, 1.5 and 2.2 (1.35 to 4.94 MeV/fm3). One-jump floors 463, 482 and 512. Critical caps 0.400, 0.388 and 0.378. No loophole at 1/3.
- **But the margin is thin.** With matter trusted to 0.85 of saturation and stiff (3.0 MeV/fm3 there), the critical cap is 0.333. The crust fit was not varied, and removing crust and nuclear matter altogether only moves the one-jump floor to 459.

## What the published papers say

- **Zhao & Lattimer, [1808.02858](https://arxiv.org/abs/1808.02858).** Sec. VII: for 1.4 suns and a 2-sun maximum, Lambda is about 59, and "By conjecture, this currently is the causal minimum value of the deformability for a 1.4M⊙ star". Sec. IX says the hybrid-star minimum is effectively the same at s = 1. Their hybrid minimum puts the transition at the lowest density allowed. They don't discuss stars beyond the 2-sun one. They also say that for s up to 1/3 there is "almost no phase space allowed for hybrid configurations" once 2 suns is required, which anticipates claim 3.
- **Alford, Burgio, Han, Taranto & Zappala, [1501.07902](https://arxiv.org/abs/1501.07902). Missing from the README.** They say disconnected hybrid branches are excluded for s up to 1/3 by the 2-sun limit, for two nuclear models. They also quote a least radius of about 11 km for a 1.4-sun star at s = 1/3 from Lattimer's 2012 review ([1305.3510](https://arxiv.org/abs/1305.3510)). That's claim 3 in radius form. What's added here is Lambda, free search and trust density.
- **Essick, [2405.05395](https://arxiv.org/abs/2405.05395), Sec. 5 and 6.** Has the loophole: stable branches of nearly any mass up to the maximum, 2-sun support, Lambda of order 10 at a sun or less, and one s = 1/3 case that fails. Claims 2 and 4 are numbers for his effect.
- **Han & Steiner, [1810.10967](https://arxiv.org/abs/1810.10967).** Already print about 40 with two transitions and a 2-sun maximum, below 59. We couldn't get below 59 with the 1.4-sun star less dense than the 2-sun one.
- **Russo & Urbano, [2512.19519](https://arxiv.org/abs/2512.19519).** 2.186 at s = 1. Ours is 0.6% lower.
- **Reed & Horowitz, [1910.05463](https://arxiv.org/abs/1910.05463).** An "absolute lower limit" of 77.35 for a 2.1-sun maximum. It fails the same way.
- **Drischler et al., [2009.06441](https://arxiv.org/abs/2009.06441), Sec. on the conformal limit.** They avoid jumps in density except at the matching point, and say disconnected branches could complicate the GW170817 limits.
- **Slow phase changes.** [2606.30264](https://arxiv.org/abs/2606.30264) maps these branches, and [2606.17231](https://arxiv.org/abs/2606.17231) reports Lambda of order 10 on them.

We found no earlier example of the critical caps, or of a stated Lambda(1.4) floor at s = 1/3 that allows for second branches. Searched on 26 December 2026: eleven web searches (twin stars, third family, conformal and causal limits, Seidov criterion, maximally compact matter, slow conversion), and Semantic Scholar's three listed citations of Essick.

## Claim 5

The prior is removed correctly. The check used two routes: posterior over prior for the binary value, with two choices of mass-ratio prior and two smoothings; and the density of samples along each star family's own curve in (Lambda1, Lambda2, mass ratio). The high-spin figure moves with the mass-ratio prior, so quote a range.

## Wording to change

1. Short answer, third bullet: "**At a cap of 1/3 the higher floor survives if phase changes are fast.** There, a 1.4-sun star needs Lambda of at least about 470, and we found no jump that gets round it. If phase changes are slow, the floor drops to about 41 or lower."
2. Claim 5: "Same, at s = 1/3 and fast phase changes: second branches exist below about 0.48 suns and above about 1.96, and none we found contains 1.4. So Lambda(1.4) is at least about 470 (463 to 512 as the nuclear pressure at saturation runs from 1.35 to 4.94 MeV/fm3)."
3. Claim 6: "A 1.4-sun second branch appears at s of about 0.40 if nuclear matter is trusted to saturation and 0.58 to 1.5 times, within one family of matter. Other families could only lower these."
4. Prediction: "...means sound beats 1/3 somewhere, nuclear matter is wrong below saturation, or phase changes are slow."
5. Known already: add Alford et al. 1501.07902, and Zhao and Lattimer's sentence on s up to 1/3.
6. LIGO: "0.19 to 0.23 (low spin) and 0.15 to 0.23 (high spin) times the peak."
7. DEAD-ENDS, second entry: replace "They exist below 0.48 suns" with "They exist below 0.48 suns and above about 1.96".

## Is it a paper?

Not as it stands. The loophole is Essick's and the s = 1/3 exclusion is largely Alford et al.'s. A short note is possible if it leads with the map: critical cap against trusted density, for fast and slow phase changes, correcting two published floors. It would need several nuclear models with their own crusts, a search beyond one family, and a specialist.

## Check it

Run from `scripts/`: `referee_t1.py` (claim 1), `referee_t2.py` (one-jump floors), `referee_claims24.py` (1, 2, 4), `referee_two.py`, `referee_struct.py`, `referee_order.py`, `referee_crit.py` (3), `referee_slow.py`, `referee_slow1.py`, `referee_slow2.py` (slow), `referee_gw170817.py` (5; needs `low.dat.gz` and `high.dat.gz`). They need gcc, NumPy and SciPy.

Solver checks: Read et al.'s SLy fit gives a 2.048-sun maximum and Lambda(1.4) = 295.7. Its unstable-mode count changes at the maximum mass. One early search used steps that were too coarse just outside a tiny core and gave false stars. The step rule was fixed and that run thrown away.
