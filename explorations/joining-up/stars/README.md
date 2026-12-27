# What one star can prove about dense matter, with no assumed model

27 December 2026. AI-made. No specialist has checked it, and no second agent has refereed it yet.

## The answer

**A new rung on the ladder.** If pressure never passes a third of energy density inside a star (physicists say its "trace anomaly" is never negative), and sound never beats light, then a stable star has `GM/(Rc²)` of at most **0.3126**. So a slowly spinning star above that would prove a negative trace anomaly, with no model of the matter assumed.

**Today's stars are nowhere near it.** They don't need a negative trace anomaly at all. The best fit that forbids one is as good as the best fit that allows one, to within 0.2 in chi-squared, for each set of radii we tried.

**The speed of sound is different.** One set of radii does push against the 1/3 limit, by about 8 in chi-squared. Other teams' radii for the same pulsars don't. So the answer now turns on how X-ray pulses are modelled, more than on which model of dense matter you pick.

Has this met the project's bar? No. It's a useful step in a narrow field.

## The ladder

| Compactness `GM/(Rc²)` above | What it proves, somewhere inside | Status |
| ---: | --- | --- |
| 0.2707 | (speed of sound)² beats 1/3 | PROVED (R25, R72) |
| **0.3126** | **pressure beats a third of energy density** | **Follows from one sign condition ([PROOF.md](PROOF.md)). That sign is NUMERICAL, with a clear margin** |
| 0.3333 | (speed of sound)² beats 0.72, and light can circle the star | PROVED (R27, R72) |
| 0.3540 | no such star | PROVED (Maeda, R72) |

All of these are for round stars that don't spin, perfect fluids, fast phase changes and Einstein's gravity.

**Why 0.3126 matters.** Published work reads the trace anomaly off a star's compactness, using a relation that nearly all sampled models follow. [Podkowka, Mendes and Poisson](https://arxiv.org/abs/1807.01565) put the change of sign at 0.262 (+0.011, -0.017). That's a fair summary of the models they sampled, but it isn't a proof. A stable star can be as compact as 0.3126 and never cross zero.

## Which mass and radius would do it? (D03)

Least radius in km. A star below the line proves the claim. The last three columns trust the SLy nuclear model up to that many times normal nuclear density. NUMERICAL, apart from the two "no nuclear input" formulas.

| Claim | Mass (Suns) | No nuclear input | 0.5 | 1 | 1.5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| sound² beats 1/3 | 1.4 | 7.64 | 7.92 | 8.10 | 8.35 |
| | 2.0 | 10.91 | 11.30 | 11.46 | 11.58 |
| | 2.073 | 11.31 | 11.71 | 11.87 | 11.95 |
| | 2.35 | 12.82 | 13.27 | 13.38 | any (max 2.11) |
| trace anomaly negative | 1.4 | 6.61 | 6.79 | 6.92 | 7.12 |
| | 2.0 | 9.45 | 9.70 | 9.85 | 10.05 |
| | 2.073 | 9.79 | 10.05 | 10.20 | 10.41 |
| | 2.35 | 11.10 | 11.39 | 11.54 | 11.72 |

With no nuclear input the lines are `R = 5.454 km` and `R = 4.724 km` per solar mass. Other nuclear models move the "1" column by up to 0.4 km ([rmin.csv](rmin.csv)).

**How far off is the best star?** This uses the public samples for PSR J0740+6620, not quoted intervals.

| Analysis | Median compactness | Share past 0.2707 | Share past the line, trusted to 1 x | Share past 0.3126 |
| --- | ---: | ---: | ---: | ---: |
| [Salmi 2024](https://arxiv.org/abs/2406.14466) | 0.245 | 6% | 25% | 0 |
| [Huang, December 2026](https://arxiv.org/abs/2612.13835), adds radio polarisation | 0.264 | 28% | 69% | 0.0004% |

The mass error counts too: 0.07 Suns moves the 0.2707 line by 0.38 km. With today's mass error and a radius good to 2%, this pulsar would need a radius of about 10 km to prove fast sound at three sigma with no nuclear physics. These shares are posterior probabilities, so they depend on each paper's priors. They aren't proofs.

## All the stars together

For each cap we searched for the matter that fits best, then compared the best fits. This is a likelihood ratio, so no prior on matter comes in. The data are J0740, J0437, J0614, J0030, GW170817's tides and the mass of J1614. Nuclear matter is trusted to saturation. Lower is better.

| Radii used | sound² ≤ 1/3 | sound² ≤ 1 | sound² ≤ 1 and no negative trace anomaly |
| --- | ---: | ---: | ---: |
| Stammler 2026 (J0437), Mauviard 2025 (J0614) | 11.99 | 4.24 | 4.22 |
| the same, with Huang's J0740 | 10.64 | 3.10 | 3.17 |
| Choudhury 2024 (J0437), Mauviard 2025 (J0614) | 9.11 | 4.19 | not run |
| Miller 2025 (J0437), Miller 2026 (J0614) | 4.58 | 3.78 | 3.77 |
| Qi 2026 (J0437), Miller 2026 (J0614) | 6.63 | 4.95 | 4.90 |

- **Sound.** The gap is 7.7 in the first row and 0.8 in the fourth. The measured radii of J0437 disagree: 11.35 (+0.40, -0.39) km from [Stammler](https://arxiv.org/abs/2610.41846) and 13.25 (+0.34, -0.35) km from [Qi](https://arxiv.org/abs/2605.05429).
- **The gap grows with trust in nuclear theory.** In the first row it's 5.4, 7.7, 10.7 and 22 for 0.5, 1, 1.5 and 2 times saturation. It's 6.3 to 19 across three nuclear models at saturation.
- **Trace anomaly.** [Brandes and Weise](https://arxiv.org/abs/2412.05923) report Bayes factors of 5.6, or 10.9 with one more pulsar, in favour of a negative value (their eq. 7). With a similar data set (`brandes` in [joint.txt](joint.txt)) our gap is 0.2 or less. So we think that preference comes from how much of the prior each side fills, not from a better fit. This isn't a rerun of their analysis: we used a later radius for J0030, and trusted nuclear matter to a slightly lower density.
- **Our best fit with no negative trace anomaly can still join perturbative QCD** at high density, by the integral test of [Komoltsev and Kurkela](https://arxiv.org/abs/2111.05350) ([pqcd.txt](pqcd.txt)).

## What came from where

| Result | What it gives |
| --- | --- |
| R25, R72 | The 1/3 rung, and the proof method the new rung extends |
| R27 | The light-ring rung |
| R23 | The kind of search that found nothing better than 0.312583 |
| R48, R49 | The radius and tide floors behind the joint fit, and the warning about slow phase changes |

## Weak points

1. **The new rung rests on a sign checked by ordinary numerics**, not with bounded rounding errors.
2. **Nobody has refereed it.** The argument is short, but it leans on R72's.
3. **Slow phase changes** let the floors in the joint fit drop a long way (R48), so the 7.7 needs fast ones.
4. **Spin is ignored.** J0740 spins 346 times a second. [Mendes and co-authors](https://arxiv.org/abs/2407.20345) find that equatorial compactness falls with spin at fixed central pressure, which suggests our lines err on the safe side. We haven't shown it.
5. **The joint fit uses quoted intervals** as split normal curves, not full samples, and takes GW170817's two stars as equal.
6. A likelihood ratio on an edge like this doesn't turn neatly into "sigma". The square root of 7.7 is 2.8, as a rough guide only.

## What it leaves open

- Does 0.3126 survive spin?
- Can the sign condition be proved with bounded rounding, as was done for R72?
- Why do X-ray teams disagree by 2 km on J0437? That now decides whether we can say sound beats 1/3.

## Check it

```bash
cd scripts
python3 trace.py     # the 0.3126, two codes and a free search (20 s)
python3 hyp.py       # the sign condition (10 s)
python3 ladder.py    # the mass-radius lines (2 min)
python3 joint.py SLy 1 xpsi 1/3        # one entry of the joint table (10 s)
python3 joint.py SLy 1 xpsi 1 1/3      # the same with p <= eps/3
```

`gwlike.py` and `samples.py` need public data files, named at the top of each. More: [PROOF.md](PROOF.md), [PRIOR-WORK.md](PRIOR-WORK.md), [DEAD-ENDS.md](DEAD-ENDS.md).
