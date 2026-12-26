# The least squeezable star (D04)

26 December 2026, revised the same day. AI-assisted. No human specialist has checked this. A second agent [tried to break it](REFEREE.md): four claims held and one needed fixing. Statements we got wrong are kept below, marked FALSE.

## The short answer

Tidal deformability, Lambda, says how easily a companion's gravity stretches a star. Black holes have zero.

- **If the squared sound speed never beats 1/3 of light's, no stable star we could build has Lambda below 22.9.** If sound can reach light speed, the figure is 2.17. The matter behind both is well known, so this part adds little.
- **A heavy pulsar doesn't raise that floor by itself.** Published papers say a 1.4-sun star must have Lambda of at least 59 because 2-sun pulsars exist. That fails if matter can jump to a much denser form. We get 2.7 for the same star, even when ordinary nuclear matter is trusted up to its normal density.
- **At a cap of 1/3 the higher floor survives if phase changes are fast.** There, a 1.4-sun star needs Lambda of at least about 470, and we found no jump that gets round it. If phase changes are slow, the floor drops to about 38 or lower.
- **LIGO can't settle it.** GW170817 makes a cap of 1/3 at best 4 to 7 times less likely than its favourite value. That's a hint, not an exclusion, and others have said much the same.

**Much of this belongs to others.** [Alford and co-authors](https://arxiv.org/abs/1501.07902) showed in 2015 that a cap of 1/3 and a 2-sun pulsar rule out separate dense branches, for two nuclear models. [Essick](https://arxiv.org/abs/2405.05395) found the loophole in 2024. What we add is a map: how low the sound cap must be to close the loophole, against how far nuclear matter is trusted.

## The map: which sound caps close the loophole?

Below the cap in the table, we found no way for matter that supports 2 suns to hold a small, dense 1.4-sun star too. NUMERICAL, for one family of matter, so every fast figure is an upper limit on the true critical cap.

| Nuclear matter trusted to (x saturation) | WFF1 (soft) | AP4 | SLy | MPA1 | MS1 (stiff) | Slow, all five |
| --- | --- | --- | --- | --- | --- | --- |
| 0.75 | 0.314 | 0.313 | 0.312 | 0.313 | 0.302 | never closes |
| 0.85 | 0.347 | 0.345 | 0.344 | 0.345 | 0.330 | never closes |
| 1 | 0.400 | 0.396 | 0.394 | 0.395 | 0.372 | never closes |
| 1.25 | 0.494 | 0.488 | 0.484 | 0.482 | 0.438 | never closes |
| 1.5 | 0.600 | 0.589 | 0.582 | 0.575 | 0.495 | never closes |
| 2 | 0.858 | 0.834 | 0.816 | 0.781 | 0.546 | never closes |

- **Fast phase changes.** A cap of 1/3 closes the loophole once nuclear matter is trusted to 0.81 to 0.86 of saturation, whichever model is right. That's a mild demand.
- **The nuclear model hardly matters up to saturation.** The caps span 0.37 to 0.40 there, though the pressures differ by a factor of four.
- **Slow phase changes.** As soon as the cap is high enough for a 2-sun star, a slow-stable 1.4-sun star exists too. At saturation that's a cap of 0.21 to 0.24. At a cap of 1/3 its least Lambda is 34 to 42 in every case we could run (trusted to 0.75 to 1.5, plus MS1 at 2).

"Fast" and "slow" compare the phase change with the star's wobble, which takes under a thousandth of a second. Which one is right isn't known.

**How precise is it?** The solver and the root-finding are good to about 0.0005. Three other things matter more:
- *Definition of saturation.* We use 0.16 baryons per cubic femtometre here. Raising it by 1.6% raises the cap by 0.006.
- *The heaviest known star.* Using 1.95 or 2.05 suns gives 0.376 or 0.413 instead of 0.394.
- *The family.* It's stiff matter to 2 suns, one jump, then stiff matter. Three small changes to it (an early jump, or softer matter on either side) all raised the cap. That suggests it's the best shape, but doesn't prove it.

At 2 times saturation the MS1 fit's own squared sound speed reaches 0.36, above some of the caps. The caps apply only beyond the trusted density.

## Claims

"Stable" means no growing radial wobble. Phase changes are fast unless we say slow. Stars don't rotate and are perfect fluids. Units have G = c = 1, and s is the cap on dp/deps, the squared sound speed.

| # | Claim | Status |
| --- | --- | --- |
| 1 | Over all stable stars, Lambda is least for matter with p = s(eps - eps0) at its heaviest mass: 2.1739 at s = 1, 8.543 at 1/2, 22.920 at 1/3. The same star is the most compact. | Idea KNOWN. The least value over all matter is a CONJECTURE. The numbers are NUMERICAL. |
| 2 | Small jumps or soft slices anywhere in that star raise Lambda, at first order. | NUMERICAL, 39 places at four values of s |
| 3 | For any mass up to that of the heaviest star, a second-branch star can come as close to claim 1's value as you like. So "least Lambda at fixed mass and heaviest mass" has no higher floor unless something else is assumed. | NUMERICAL, down to 1 part in 10,000 at four mass ratios |
| 4 | With SLy nuclear matter up to saturation and a 2-sun first branch, a 1.4-sun star can have Lambda = 2.7 (s = 1), 6.1 (0.7) or 17.7 (0.5). One-jump floors are 59, 104 and 194. | NUMERICAL. The values are examples, not proven least values. |
| 5 | Same, at s = 1/3 and fast phase changes: second branches exist below about 0.48 suns and near 2 (1.98 to 2.03 where separate), and none we found contains 1.4. So Lambda(1.4) is at least about 470. The referee gets 463 to 512 as the nuclear pressure at saturation runs from 1.35 to 4.94 MeV/fm3. | NUMERICAL. As a floor, CONJECTURE. |
| 5a | Same, but slow phase changes: a 1.4-sun star has Lambda = 37.9 and a radius of 9.7 km. | NUMERICAL. Our code, the referee's, and its separate frequency test agree. |
| 6 | The map above: with fast phase changes, a 1.4-sun second branch appears at s of 0.394 (SLy trusted to saturation) or 0.582 (1.5 times). Other families could only lower these. | NUMERICAL, within one family |
| 6a | With slow phase changes, no cap that allows a 2-sun star closes the loophole. | NUMERICAL, five nuclear models |
| 7 | "No star under 0.9 suns can have Lambda below 150" (our idea T15-20). | FALSE: 2.5 is possible |

### What we said first, and got wrong

- "At a cap of 1/3 the higher floor survives." **FALSE** if phase changes are slow.
- "Second branches exist only below 0.48 suns" at s = 1/3. **FALSE.** Separate ones exist near 2 suns too.
- "A 1.4-sun second branch needs s above 0.41 if nuclear matter is trusted to saturation, 0.63 to 1.5 times and 0.88 to twice." **FALSE**, too high. The old scan stepped over very narrow branches.
- "Phase transitions can't be the excuse" for a small Lambda. **FALSE** unless they're fast.

### Floors for a 1.4-sun star, heaviest star at least 2 suns, fast phase changes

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

| Cap s, nuclear matter to saturation, fast | Least binary value for GW170817 | Best allowed fit against the peak, low spin / high spin |
| --- | --- | --- |
| 1/3 | about 540 | 0.19 to 0.23 / 0.15 to 0.23 (ours and the referee's) |
| 0.4 | about 355 | 0.30 / 0.34 |
| 0.5 | about 220 | 0.97 / 0.91 |

- These use the one-jump floor. Above s = 0.394, or at any cap with slow phase changes, a second branch would loosen them. With slow changes, GW170817 probably says little against 1/3, but we haven't run that fit.
- **Is any object forced to be a black hole?** Not by Lambda. By mass, a cap of 1/3 beyond saturation limits a non-rotating star to about 2.50 suns. That's below GW190814's 2.6, but the idea is KNOWN (Drischler et al.), and spin raises the limit.
- **GW230529 and GW190425** don't help. The first follows its prior. The second only limits Lambda from above.
- **A smoking gun is far off.** Scaling GW170817's error of 80 to 200 with loudness, telling 22.9 from zero at three sigma needs a signal-to-noise ratio of roughly 350 to 900. For 2.17 it's 4,000 to 9,000. These are rough scalings, not forecasts.

**It predicts something.** Given 2-sun pulsars, one 1.4-sun star with Lambda clearly below 470 means sound beats 1/3 somewhere, or nuclear matter is wrong below saturation, or phase changes are slow. Within our family of matter, clearly below about 34 would remove the last excuse. The full version is in [prediction.toml](prediction.toml).

## Known already, and what we add

We opened all of these.

- **Alford, Burgio, Han, Taranto & Zappala, [1501.07902](https://arxiv.org/abs/1501.07902), Sec. II.** The closest on 1/3. For two nuclear models, one constant sound speed beyond a jump and a 2-sun star, separate branches "are excluded" at a cap of 1/3 or less. They also quote a least radius of about 11 km for a 1.4-sun star. We missed this paper at first. Our additions are Lambda, free search, slow phase changes, and a trusted density that isn't tied to the jump.
- **Zhao & Lattimer, [1808.02858](https://arxiv.org/abs/1808.02858), Sec. VII and IX.** They have claim 1's matter and the floor against mass for s from 1/5 to 1, labelled a conjecture. We reproduce their fitted curves to better than 1% at up to 0.9 of the heaviest mass, and to 6% at 0.95. Sec. IX says hybrid stars share that minimum. Claims 3 and 4 contradict this when a second branch is allowed. They also say that up to s = 1/3 there is "almost no phase space allowed for hybrid configurations", which anticipates claim 5.
- **Russo & Urbano, [2512.19519](https://arxiv.org/abs/2512.19519).** Overall least value 2.186 at s = 1. We get 2.1739 with two codes.
- **Han & Steiner, [1810.10967](https://arxiv.org/abs/1810.10967).** Least Lambda(1.4) of about 60 with one transition and 40 with two.
- **Essick, [2405.05395](https://arxiv.org/abs/2405.05395), Sec. 5.** The loophole. Strong high-density transitions give small stable stars of nearly any mass, some with Lambda of order 10, while keeping a 2-sun branch. He warned against reading a small Lambda as a black hole, and saw one case with s = 1/3 fail. So the loophole itself is his.
- **Drischler et al., [2009.06441](https://arxiv.org/abs/2009.06441); Reed & Horowitz, [1910.05463](https://arxiv.org/abs/1910.05463).** Both already say GW170817 plus a 2-sun pulsar strains a cap of 1/3.
- **Slow phase changes: Mariani et al., [2606.30264](https://arxiv.org/abs/2606.30264); Zhang, [2606.17231](https://arxiv.org/abs/2606.17231).** The first maps slow-stable branches that fall from the heaviest star, as ours do. The second has Lambda of order 10 on them. Neither gives a critical cap.
- **Montana et al., [1811.10929](https://arxiv.org/abs/1811.10929).** Twin stars and GW170817, without a floor.

We found no earlier example of three things: that the fixed-mass floor falls all the way to the overall one, the map of critical caps, or a stated Lambda(1.4) floor at 1/3 that allows for second branches. The referee searched again and found none either. Searched on 26 December 2026: arXiv (abstract searches on tidal deformability with sound speed, lower bound, causality, conformal, twin stars, compactness, sub-solar), Semantic Scholar's citation lists for the first paper (in part) and the fourth, and the web. INSPIRE's citation search failed, so coverage of citing papers is thin.

## Limits

- **Claim 5 needs fast phase changes** and nuclear matter trusted to about 0.82 of saturation (0.81 to 0.86 across five models).
- All five nuclear models share one crust, and are fits by Read et al. rather than the original tables.
- Claims 5 and 6 assume the first branch reaches 2 suns before the big jump. The referee searched other orders and found nothing lower at 1/3. Our own free search is weak evidence, because it missed a known answer at s = 0.5.
- The very dense small stars may never form. [Naseri & Paschalidis, 2609.16126](https://arxiv.org/abs/2609.16126) find it hard for ordinary twin stars. Essick notes that high-density theory may also rule out the lightest ones.
- The GW170817 test uses only the binary deformability, one waveform model and one smoothing choice (20 to 50 gave similar answers at 540).

## Check it

```bash
cd scripts
python3 verify.py                # about a minute: both codes and every main number
python3 verify.py /path/to/data  # adds GW170817, under a minute more
```

You need g++, NumPy and SciPy. For the data, put `low_spin_PhenomPNRT_posterior_samples.dat.gz` and `high_spin_PhenomPNRT_posterior_samples.dat.gz` in one folder. They come from `https://dcc.ligo.org/public/0150/P1800061/011/`.

| File | Job |
| --- | --- |
| `scripts/love.cpp`, `love.py` | Main solver |
| `scripts/independent.py` | Second solver, different variables and equation |
| `scripts/least.py`, `search_min.py` | Claims 1 and 2 |
| `scripts/two_branch.py` | Claim 3 |
| `scripts/caps.py`, `caps_checks.py` | The map, fast and slow (claims 5a, 6, 6a) |
| `scripts/anchored.py`, `loophole.py`, `search_anchored.py` | Claims 4, 5 and 7 |
| `scripts/critical.py` | The old scan. FALSE results, kept for the record |
| `scripts/referee_*.py` | The referee's own code |
| `scripts/gw170817.py`, `events.py` | LIGO data |

See [LOG.md](LOG.md) for every step, including the wrong turns, and [DEAD-ENDS.md](DEAD-ENDS.md) for what failed.

## What to try to break

1. Find a stable star with dp/deps at most 1/3 and Lambda below 22.92.
2. With SLy matter up to saturation and a cap of 1/3, fast phase changes and matter that also supports 2 suns, find a 1.4-sun star with Lambda below 460.
3. Find matter that beats any fast cap in the map. Ours is one family.
4. Show that the second-branch stars are unstable in some way we didn't test, such as non-radially.
