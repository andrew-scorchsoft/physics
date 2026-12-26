# The least squeezable star (D04)

26 December 2026. AI-assisted. No specialist has checked this, and no second agent has tried to break it yet.

## The short answer

Tidal deformability, Lambda, says how easily a companion's gravity stretches a star. Black holes have zero.

- **If the squared sound speed never beats 1/3 of light's, no stable star we could build has Lambda below 22.9.** If sound can reach light speed, the figure is 2.17. The matter behind both is well known, so this part adds little.
- **A heavy pulsar doesn't raise that floor by itself.** Published papers say a 1.4-sun star must have Lambda of at least 59 because 2-sun pulsars exist. That fails if matter can jump to a much denser form. We get 2.7 for the same star, even when ordinary nuclear matter is trusted up to its normal density.
- **At a cap of 1/3 the higher floor survives.** There, a 1.4-sun star needs Lambda of at least 470, and we found no jump that gets round it.
- **LIGO can't settle it.** GW170817 makes a cap of 1/3 at best 5 to 6 times less likely than its favourite value. That's a hint, not an exclusion, and others have said much the same.

It's a useful note and a correction. It isn't a full paper yet.

## Claims

"Stable" means no growing radial wobble when phase changes happen fast. Stars don't rotate and are perfect fluids. Units have G = c = 1, and s is the cap on dp/deps, the squared sound speed.

| # | Claim | Status |
| --- | --- | --- |
| 1 | Over all stable stars, Lambda is least for matter with p = s(eps - eps0) at its heaviest mass: 2.1739 at s = 1, 8.543 at 1/2, 22.920 at 1/3. The same star is the most compact. | Idea KNOWN. The least value over all matter is a CONJECTURE. The numbers are NUMERICAL. |
| 2 | Small jumps or soft slices anywhere in that star raise Lambda, at first order. | NUMERICAL, 39 places at four values of s |
| 3 | For any mass up to that of the heaviest star, a second-branch star can come as close to claim 1's value as you like. So "least Lambda at fixed mass and heaviest mass" has no higher floor unless something else is assumed. | NUMERICAL, down to 1 part in 10,000 at four mass ratios |
| 4 | With SLy nuclear matter up to saturation and a 2-sun first branch, a 1.4-sun star can have Lambda = 2.7 (s = 1), 6.1 (0.7) or 17.7 (0.5). One-jump floors are 59, 104 and 194. | NUMERICAL. The values are examples, not proven least values. |
| 5 | Same, at s = 1/3: second branches exist only below 0.48 suns, so Lambda(1.4) is at least 470. | NUMERICAL (20,000 random trials, plus scans). As a floor, CONJECTURE. |
| 6 | A 1.4-sun second branch needs s above 0.41 if nuclear matter is trusted to saturation, 0.63 to 1.5 times and 0.88 to twice. | NUMERICAL, within one family of matter |
| 7 | "No star under 0.9 suns can have Lambda below 150" (our idea T15-20). | FALSE: 2.5 is possible |

### Floors for a 1.4-sun star, heaviest star at least 2 suns

| Cap s | Nuclear matter trusted to | One jump | Second branch |
| --- | --- | --- | --- |
| 1 | 1 x saturation | 59 | 2.7 |
| 1 | 2 x | 71 | 5.7 |
| 0.7 | 1 x | 104 | 6.1 |
| 0.5 | 1 x | 194 | 17.7 |
| 0.5 | 1.5 x | 208 | none found |
| 1/3 | 1 x | 470 | none found |
| 1/3 | 1.5 x | 496 | none found |

### Why the second branch works

Build a first star from fairly loose matter until it weighs 2 suns. Let the centre then jump to matter many times denser. Stars collapse until a small, dense one forms with a thin coat of the old matter. The coat hardly changes Lambda, so the small star is nearly the extreme star of claim 1. White dwarfs and neutron stars are related in the same way.

If sound is slow, the 2-sun star already needs a hard-squeezed centre. The coat is then too thick, and the small star can't settle.

## What LIGO's data say

We used the likelihood of the binary deformability (posterior divided by prior), because the priors do a lot of work here. `results/gw170817.csv` has every case.

| Cap s, nuclear matter to saturation | Least binary value for GW170817 | Best allowed fit against the peak, low spin / high spin |
| --- | --- | --- |
| 1/3 | about 540 | 0.19 / 0.16 |
| 0.4 | about 355 | 0.30 / 0.34 |
| 0.5 | about 220 | 0.97 / 0.91 |

- These use the one-jump floor. Above s = 0.41 a second branch would loosen them further.
- **Is any object forced to be a black hole?** Not by Lambda. By mass, a cap of 1/3 beyond saturation limits a non-rotating star to about 2.50 suns. That's below GW190814's 2.6, but the idea is KNOWN (Drischler et al.), and spin raises the limit.
- **GW230529 and GW190425** don't help. The first follows its prior. The second only limits Lambda from above.
- **A smoking gun is far off.** Scaling GW170817's error of 80 to 200 with loudness, telling 22.9 from zero at three sigma needs a signal-to-noise ratio of roughly 350 to 900. For 2.17 it's 4,000 to 9,000. These are rough scalings, not forecasts.

**If claim 5 holds, it predicts something.** Given 2-sun pulsars, one well-measured 1.4-sun star with Lambda clearly below 470 means sound beats 1/3 somewhere, or that nuclear matter is wrong below saturation. Phase transitions can't be the excuse.

## Known already, and what we add

We opened all of these.

- **Zhao & Lattimer, [1808.02858](https://arxiv.org/abs/1808.02858), Sec. VII and IX.** They have claim 1's matter and the floor against mass for s from 1/5 to 1, labelled a conjecture. We reproduce their fitted curves to better than 1% at up to 0.9 of the heaviest mass, and to 6% at 0.95. Sec. IX says hybrid stars share that minimum. Claims 3 and 4 contradict this when a second branch is allowed.
- **Russo & Urbano, [2512.19519](https://arxiv.org/abs/2512.19519).** Overall least value 2.186 at s = 1. We get 2.1739 with two codes.
- **Han & Steiner, [1810.10967](https://arxiv.org/abs/1810.10967).** Least Lambda(1.4) of about 60 with one transition and 40 with two.
- **Essick, [2405.05395](https://arxiv.org/abs/2405.05395), Sec. 5.** The closest. Strong high-density transitions give small stable stars of nearly any mass, some with Lambda of order 10, while keeping a 2-sun branch. He warned against reading a small Lambda as a black hole, and saw one case with s = 1/3 fail. So the loophole itself is his.
- **Drischler et al., [2009.06441](https://arxiv.org/abs/2009.06441); Reed & Horowitz, [1910.05463](https://arxiv.org/abs/1910.05463).** Both already say GW170817 plus a 2-sun pulsar strains a cap of 1/3.
- **Montana et al., [1811.10929](https://arxiv.org/abs/1811.10929).** Twin stars and GW170817, without a floor.

We found no earlier example of three things: that the fixed-mass floor falls all the way to the overall one, the critical caps in claim 6, or the check that 1/3 survives second branches. Searched on 26 December 2026: arXiv (abstract searches on tidal deformability with sound speed, lower bound, causality, conformal, twin stars, compactness, sub-solar), Semantic Scholar's citation lists for the first paper (in part) and the fourth, and the web. INSPIRE's citation search failed, so coverage of citing papers is thin.

## Limits

- **Claim 5 leans on nuclear matter near its normal density.** Trust it only to 0.75 of saturation and the second branch returns at s = 0.33.
- We used one fit to one nuclear model (SLy). Moving its pressure up or down by a factor of 1.4 changed the critical cap from 0.41 to 0.43 at most.
- Claims 5 and 6 assume the first branch reaches 2 suns before the big jump. The free search allowed other orders and found nothing lower at 1/3, but it missed a known answer at s = 0.5, so it's weak evidence.
- If phase changes are slow, more stars count as stable and floors could drop. We didn't test that.
- The very dense small stars may never form. [Naseri & Paschalidis, 2609.16126](https://arxiv.org/abs/2609.16126) find it hard for ordinary twin stars. Essick notes that high-density theory may also rule out the lightest ones.
- The GW170817 test uses only the binary deformability, one waveform model and one smoothing choice (20 to 50 gave similar answers at 540).

## Check it

```bash
cd scripts
python3 verify.py                # about 25 seconds: both codes and every main number
python3 verify.py /path/to/data  # adds GW170817, under a minute more
```

You need g++, NumPy and SciPy. For the data, put `low_spin_PhenomPNRT_posterior_samples.dat.gz` and `high_spin_PhenomPNRT_posterior_samples.dat.gz` in one folder. They come from `https://dcc.ligo.org/public/0150/P1800061/011/`.

| File | Job |
| --- | --- |
| `scripts/love.cpp`, `love.py` | Main solver |
| `scripts/independent.py` | Second solver, different variables and equation |
| `scripts/least.py`, `search_min.py` | Claims 1 and 2 |
| `scripts/two_branch.py` | Claim 3 |
| `scripts/anchored.py`, `loophole.py`, `critical.py`, `search_anchored.py` | Claims 4 to 7 |
| `scripts/gw170817.py`, `events.py` | LIGO data |

See [LOG.md](LOG.md) for every step, including the wrong turns, and [DEAD-ENDS.md](DEAD-ENDS.md) for what failed.

## What to try to break

1. Find a stable star with dp/deps at most 1/3 and Lambda below 22.92.
2. With SLy matter up to saturation and a cap of 1/3, find a 1.4-sun star with Lambda below 470 whose matter also supports 2 suns. Three stable branches are the least explored corner.
3. Show that the second-branch stars are unstable in some way we didn't test, such as non-radially.
