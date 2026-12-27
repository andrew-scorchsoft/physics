# What one star can prove about dense matter, with no assumed model

27 December 2026, corrected the same day. AI-made. Two other AI agents refereed the limit, and a third rechecked the data. No specialist has.

## The answer

**One star could prove that pressure beats a third of energy density inside it.** Hermann Bondi had the idea first, in 1964. If density never rises outwards and is always at least three times the pressure, they showed that `GM/(Rc²)` stays below 0.319 ([paper](https://doi.org/10.1098/rspa.1964.0234)). We've read only their abstract. A more compact star must break one of those conditions.

**We tighten their number by 2% to 3%.** If sound can't beat light either, and the star is stable, the limit is **0.312583**. Physicists call the sign of `eps - 3p` the sign of the "trace anomaly", and argue about whether it can go negative.

**One pulsar may already be close.** PSR J1614-2230's first X-ray radius puts 14% of its probability past 0.3126. That proves nothing yet: the source is faint and only one team has measured it.

**Today's data don't settle either big question:**
- **Does sound beat 1/3 of light's speed squared?** One set of X-ray radii says probably. Rival radii for the same pulsar don't.
- **Does the trace anomaly go negative?** The best fits with and without it are equally good.

This doesn't meet the project's bar. It's a useful step in a narrow field.

## The ladder

| `GM/(Rc²)` above | Somewhere inside the star | Status |
| ---: | --- | --- |
| 0.2707 | sound squared beats 1/3 | PROVED (R25, R72) |
| **0.312583** | **pressure beats a third of energy density** | **PROVED, computer-assisted ([PROOF.md](PROOF.md)). Rests on R72** |
| 0.3333 | sound squared beats 0.72, and light can circle the star | PROVED (R27, R72) |
| 0.3540 | no such star | PROVED (Maeda, R72) |

**The new rung in full.** A perfect-fluid star with `0 <= dp/deps <= 1`, `p <= eps/3` everywhere and fast phase changes, that isn't unstable to radial motion, has `GM/(c²R) < 0.312583`. A strictly stable star with 0.3125826 exists. Two independent programs prove the key condition and `< 0.31259`. One of them proves the last digit.

So a star above the rung breaks at least one of those conditions, or Einstein's gravity. The proof ignores spin. For our stiffest star, spin raises the limit a little: to about 0.3128 at 346 turns a second, which moves the radius by under 10 m (NUMERICAL). Use 0.313 for a real pulsar.

## Which mass and radius would do it? (D03)

A star smaller than this proves the claim. Radii in km.

| Mass (Suns) | Sound² beats 1/3: no nuclear input | the same, SLy trusted to saturation | Trace anomaly negative: no nuclear input | the same, SLy trusted to saturation |
| ---: | ---: | ---: | ---: | ---: |
| 1.4 | 7.64 | 8.1 | 6.61 | 6.9 |
| 1.937 (J1614) | 10.57 | 11.2 | 9.15 | 9.6 |
| 2.0 | 10.91 | 11.5 | 9.45 | 9.9 |
| 2.073 (J0740) | 11.31 | 11.9 | 9.79 | 10.2 |

The "no nuclear input" lines are 5.454 and 4.724 km per solar mass, straight from the ladder. The SLy lines are NUMERICAL, and include the star's whole crust. [rmin.csv](rmin.csv) has other nuclear models, but it cuts off the outer crust, so its radii are up to 0.06 km small for SLy.

**How close are real stars?** Shares of the public samples. They depend on each paper's priors, so they aren't proofs.

| Star | Radius (km) | Past 0.2707 | Past 0.3126 |
| --- | --- | ---: | ---: |
| J1614 ([Mauviard, August 2026](https://arxiv.org/abs/2609.00172)) | 10.06 (+1.25, -0.87) | 68% | 14% |
| J0740 ([Salmi 2024](https://arxiv.org/abs/2406.14466)) | 12.49 (+1.28, -0.88) | 6% | 0 |
| J0740 ([Huang, December 2026](https://arxiv.org/abs/2612.13835), adds radio data) | 11.59 (+0.64, -0.57) | 28% | 0.0004% |

## All the stars together

For each limit we searched for the matter that fits best, then compared the best fits. No prior on matter comes in. The gap is how much worse the fit gets, in chi-squared, if sound squared can't pass 1/3. NUMERICAL, with fast phase changes.

| Radii used for J0437 and J0614 | Our gap | The checker's gap | Checker's, with J1614's radius |
| --- | ---: | ---: | ---: |
| [Stammler](https://arxiv.org/abs/2610.41846), [Mauviard](https://arxiv.org/abs/2506.14883) | 7.7 | 7.2 | 7.2 |
| [Choudhury](https://arxiv.org/abs/2407.06789), Mauviard | 4.9 | 5.8 | 6.9 |
| [Miller](https://arxiv.org/abs/2512.08790), [Miller](https://arxiv.org/abs/2609.00965) | 0.9 | 1.9 | 3.6 |
| [Qi](https://arxiv.org/abs/2605.05429), Miller | 1.8 | 1.5 | 4.3 |

We used quoted intervals and one nuclear model. The checker used full samples where they exist, and let nuclear theory vary, so prefer those numbers.

- **What does a gap of 7 to 8 mean?** The checker made 4,000 fake data sets in which 1/3 is true, for each of three sets of radii. With the first row's radii, 1.2% had a gap as big as the real one (8.1 by the method used there), and 2.3% passed 7.1. So it turns up about once in 30 to 80 tries. Worth noticing, not proof.
- **A gap of 1 to 2 means nothing.** The middle fake data set gives about 1.5.
- **More trust in nuclear theory widens it.** In our first row, the gap is 5.4, 7.7, 10.7 and 22 if theory holds to 0.5, 1, 1.5 and 2 times saturation. At saturation, three nuclear models give 6.3 to 19.
- **J0437 matters most.** Its published radius runs from 11.35 to 14.12 km, from overlapping data. The fakes don't cover that kind of modelling error.
- **The trace anomaly.** Forbidding a negative one costs 0.2 or less in our fits. The checker found 0.1 or less in most mixes, and 0.5 at worst.

[Brandes and Weise](https://arxiv.org/abs/2412.05923) report Bayes factors of 5.6 to 10.9 for a negative trace anomaly. That answers a different question: which side fits better on average over a prior, not which has the better best fit. They made no mistake that we know of. In the checker's imitation of their method, the factor changes by about two with the prior alone. It never reached 5.6, so we can't say how much of their figure comes from the prior.

## What was checked, and what changed

| Part | Checked by | Changed since? |
| --- | --- | --- |
| The limit and its proof | [First referee](REFEREE.md), then a [second](REFEREE-2.md) with a separate program | Yes. We put in the text repairs they asked for. Nobody has reread the merged version |
| The data and who came first | [Data check](CHECK.md) | Yes. We reran the Miller and Qi rows with the right radii, and added J1614 and Bondi. We then found and fixed a wrong error bar the check had missed, on Huang's J0740. No gap in the table uses it |

What we got wrong is marked FALSE in [DEAD-ENDS.md](DEAD-ENDS.md). R72 has its own referees, and no specialist has checked it either.

## What came from where

- **R25, R72:** the 1/3 rung, the method of proof, and the certificate for the simplest stars.
- **R27:** the light-ring rung.
- **R48, R49:** the joint fit's code, and the warning that slow phase changes would weaken it a lot.

## What this leaves open

1. **What does Bondi's full paper say?** We find a star at 0.3228 that seems to meet their conditions, above their 0.319. Do they assume something more?
2. **Is J1614 really that small?** A second team's radius, good to 0.5 km, would test the 1/3 rung with no nuclear theory.
3. **Why do X-ray teams get 11.35 to 14.12 km for J0437?** They disagree about its non-thermal X-rays. Fitting all the models to one data set would show how much that matters.
4. **Does the evidence for a negative trace anomaly survive a change of prior?** Rerun Brandes and Weise's own code with a flat prior on sound squared, and report the best fit on each side.
5. **Does the limit hold for slow phase changes?** Without stability we find 0.3170, but only by searching one family of stars.
6. **Can the key condition be proved by hand?** That would cover every pair of limits on sound and pressure at once.

## Check it

```bash
cd scripts
python3 trace.py                       # the limit, two codes and a free search (20 s)
python3 joint.py SLy 1 xpsi 1/3        # one entry of the joint fit (10 s)
python3 joint.py SLy 1 xpsi 1 1/3      # the same with p <= eps/3
```

Proof programs: [`referee-code`](referee-code) and [`referee-code-2`](referee-code-2). Data check: [`check-code`](check-code). Earlier work: [PRIOR-WORK.md](PRIOR-WORK.md).
