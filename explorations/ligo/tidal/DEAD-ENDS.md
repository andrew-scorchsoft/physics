# Dead ends

- **"A heavy pulsar sets a least Lambda for a 1.4-sun star": FALSE if a second stable branch is allowed.** The published floor of 59 (sound up to light speed, heaviest star 2 suns) drops to 2.7 with nuclear matter up to saturation, and to 2.17 with no nuclear input. `results/two_branch.csv`, `results/anchored.csv`.
- **"No second branch at all if sound stays below 1/3": FALSE.** They exist below 0.48 suns and also near 2 suns (1.98 to 2.03 where separate), when ordinary matter is trusted to saturation. Our first scan missed the light ones because its jumps were too small, and the second missed the heavy ones because its steps were too coarse.
- **T15-20, "no star under 0.9 suns can have Lambda below 150": FALSE.** A 0.9-sun star has 2.5, with SLy matter to 1.1 times saturation, a 2-sun first branch and dp/deps up to 1. A second code agrees on a sister star (3.16). Its radius would be under 5 km, and we know of no way to form it.
- **T19-04's figure of 2.18 is slightly high.** Both our codes give 2.1739. The published 2.186 seems to come from a star just short of the heaviest one: at 99.5% of the critical pressure we get 2.185.
- **Random-start evolution can't be trusted here.** At s = 1 it missed a star 20 times lower that we already knew about. Seeding helped at s = 1 and still failed at s = 0.5. Use the direct scan.
- **Telling a star at the floor from a black hole with LIGO now.** At 1/3 the floor is 22.9, against GW170817's uncertainty of 80 to 200.
- **Lambda tests on GW230529, GW190425 and GW190814.** Prior-dominated, one-sided or no tidal information.
- **Turning G08's proof into a proof here.** Not tried beyond a sketch. The compactness ceiling alone gives no floor on Lambda, because the Love number k2 also varies. The interval search would need one more variable.
- **"The floor of 470 at a cap of 1/3 can't be dodged by phase transitions": FALSE for slow ones.** Lambda falls to 38. Found by the referee. `results/caps_*_slow.csv`.
- **Finding a threshold by looking for branches.** At the critical cap the branch shrinks to a point, so any grid steps over it. `critical.py` gave 0.41, 0.63 and 0.33 where the answers are 0.394, 0.582 and 0.312. Solve for the point where the mass curve goes flat (`caps.py`).
