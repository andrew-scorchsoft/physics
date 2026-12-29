# Referee report: the frozen rule in four dimensions

*29 December 2026. One hostile AI referee with its own programs. No specialist has checked this. I judged the proofs ([PROOF-CHECK.md](PROOF-CHECK.md)) and saved my numbers before opening [the tester's report](../four-d/REPORT.md) or its code.*

## Verdict

**The tester's numbers hold up. The rule passes F1, F2 and F3 as they were written. But two of the conclusions drawn from them are too strong, and F1 to F3 were easier to pass than they look.**

| Item | Verdict | How sure |
| --- | --- | --- |
| **Proposition A** | **Correct.** After one switch, noise between two points grows at most like τ, wherever the switch is and in every frame | PROVED. Read line by line |
| **Proposition B** | **Correct**, for a switch at a fixed time and a receiver with a fixed velocity. Not uniform in velocity | PROVED. Two small gaps, filled below |
| **F1, average** | **Pass.** The error shrinks for both cases, roughly as 1/√density | NUMERICAL, my own solver |
| **F2, growth** | **Pass** for the switch. For the drift it rests on Theorem 15, whose chain bound I only re-derived roughly | PROVED for the switch |
| **F3, use** | **Pass.** At every density we could test, step by step fails first, by a wide margin | NUMERICAL |
| **"The rule works in four dimensions for a mass that changes in time"** | **Not fair without conditions.** At mass × spacing near 1 it doesn't work: the average alone is wrong by more than the signal | see "A fair sentence" |
| **"The judge was wrong that noise outlasts the signal"** | **Overclaimed.** Both statements are right, for different receivers | PROVED one way, NUMERICAL the other |

**What the tester missed, in order of importance:**

1. **At density 1 the rule loses to doing almost nothing.** One kernel with the average mass, and no insertions, has a smaller total error in every run with the switch half-way (seven, from τ = 4 to 28) and in all three drift runs. That rival never gets better with density, so this is about density 1, not about the rule in general.
2. **The test's detector sat in a flattering place.** With the switch half-way, the detector sits close to where the true wave refocuses (2 to 2.4 times the switch time). The signal there is 2 to 7 times bigger than for a switch at three-quarters of the way. With that later switch, noise passes signal at τ ≈ 22 at density 1.
3. **Most of the error at density 1 has one cause and a cheap fix.** K_m hides a small massless wave. Scaling the link term by a fixed number removes it and cuts the average's error by up to 14 times.

## The proofs

- **One insertion: right.** With one switch, points after it carry the receiver's label and drop out. My web program solves the general rule and the one-insertion formula separately, and they agree to every printed digit.
- **The receiver's label matters.** The mirror rule, with the *sender's* label in the kernel, also has one insertion and is the same by symmetry. But its inserted points lie *after* the switch, so a receiver that waits does badly: noise over signal for single points is 20 at τ = 40 and 59 at τ = 80 (switch at 6, density 1), against 0.5 for the frozen rule. In short: the receiver's label is better if you wait, and the sender's is better soon after the switch.
- **The link term is handled.** Its height grows as √density, but its width shrinks to match. So the bound stays finite at high density. It also doesn't go to zero.
- **Gap 1.** "Noise over signal levels off" needs the true wave's size never to vanish. It doesn't: after the switch each wave splits into two parts with α² − β² = 1, so they can't cancel. And the proof gives "stays bounded", not "levels off".
- **Gap 2.** For blurred ends, an inserted point can also be a source or receiver point of the other copy. Those terms are finite in number and bounded the same way.
- **Uniformity.** A holds in every frame, but its constant depends on density. B's constant grows with the receiver's speed. A receiver moving fast enough sees the switch noise for as long as you like.
- **Both are for single points.** The blurred version follows with constants nobody has worked out. Neither proof says the noise is *small*.

## The light-cone noise, worked out without sprinkling

For single points, the largest part of the noise after a switch comes from one inserted point counted twice. Mecke's formula turns it into a two-dimensional integral ([mecke.py](mecke.py)). It explains all of it:

| Single points at rest, noise over signal | τ = 12 | 20 | 40 | 80 | 160 |
| --- | --- | --- | --- | --- | --- |
| Switch half-way, density 1 | 2.2 | 5.1 | 15 | 45 | 128 |
| Switch half-way, density 256 | 4.8 | 10 | 29 | 82 | 232 |
| Switch fixed at 6, density 1 | 2.2 | 0.68 | 0.49 | 0.46 | 0.45 |
| Switch fixed at 6, density 256 | 4.8 | 0.29 | 0.21 | 0.20 | 0.19 |

The first two rows grow as τ^1.5, because the noise settles at a constant: 0.0047 at density 1, and at most Δ/√(192π³) = 0.013 at high density. Webs give 5.6 ± 0.3 at τ = 20, against 5.1 from this one term.

## Was the judge wrong?

No. The meeting sphere of the two light cones sits half-way in time between source and receiver.

| Receiver | What happens | Who said it |
| --- | --- | --- |
| Reads **before** twice the switch time | The sphere lies before the switch, noise is stuck at a constant, and the signal falls. Noise outlasts it, and more points don't help | The referee and the judge. **Right** |
| Waits **past** twice the switch time | Noise falls with the signal. The ratio stays bounded | The tester. **Right** |

The judge's sentence left out which receiver it meant. So "a correction" should read "a condition that was missing". It still matters: there's no bound on noise over signal that holds for every switch time at once.

## F1. The averaged equation

My solver works mode by mode from the count formula, with a blurred source and detector. Error over signal, over the last period (4.4/M) up to τ. [f1_switch.txt](f1_switch.txt), [f1_main.txt](f1_main.txt).

| Density | Mass × spacing | Switch, τ=12 | Tester | Drift, τ=12 | Tester | Switch at 20: τ=30 | τ=40 | Drift, τ=40 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 1 | 1.79 | 1.76 | 0.63 | 0.68 | 12 | 7.5 | 2.5 |
| 4 | 0.71 | 0.42 | 0.38 | 0.26 | 0.28 | 2.2 | 0.94 | 0.54 |
| 16 | 0.5 | 0.16 | 0.13 | 0.15 | 0.16 | 0.83 | 0.25 | 0.26 |
| 256 | 0.25 | 0.046 | 0.044 | 0.050 | 0.051 | 0.20 | 0.060 | 0.097 |
| 1,024 | 0.18 | 0.027 | 0.027 | – | 0.028 | 0.11 | 0.033 | 0.063 (coarser grid) |

- **We agree.** The small differences come from my window being 4.4/M long and theirs 4/M.
- **The τ = 12 column is kind.** The error is worst between the switch and twice the switch time, not at the end. At density 16, with the switch at 20, it's 0.83 at τ = 30 and only 0.25 at τ = 40.
- **For under 10% error** at the worst moment you need density of about 60 to 100 for a run of 12/M, and a little over 1,000 for a run of 40/M. That's mass × spacing of about 0.35 and 0.18.

**What "signal" means when K_m has a massless part.** I used the true wave, never K_m's own average, so the massless part counts as error. For one constant mass it's harmless: it runs along the light cone, and a detector at rest never sees it (error under 1% from τ = 12 on). After a switch it isn't. The false waves of the two masses meet at the sphere above and leave a constant error, about Δκ₁κ₂/8π, that never falls. At density 1 that's about 0.002, more than the signal after τ ≈ 12.

The strength κ is −(mℓ)⁴ [0.118 + 0.0149 ln(1/(mℓ)⁴)], where ℓ is the spacing ([kappa.py](kappa.py)). The log explains why the tester got −0.12 at one end and −0.21 at the other. The log's size follows from the series, and the constant is fitted. NUMERICAL.

**A fix worth testing.** Multiply the link term by (1 − κ). This is one number for each mass, and it still uses only the order.

| Average's error over signal, switch at 20 | τ = 25 | 30 | 35 | 40 |
| --- | --- | --- | --- | --- |
| Density 1, as published | 5.1 | 12 | 25 | 7.5 |
| Density 1, link scaled | 1.0 | 1.3 | 1.8 | 0.34 |
| Density 16, as published | 0.48 | 0.83 | 0.65 | 0.25 |
| Density 16, link scaled | 0.43 | 0.52 | 0.59 | 0.13 |

On webs at density 1 the total error falls from 0.85, 1.09 and 1.21 of the signal to 0.45, 0.32 and 0.51 (τ = 12, 20 and 28). Noise is a little worse at 12 (0.26 to 0.33) and better at 20 and 28 ([noise_linkscaled.txt](noise_linkscaled.txt)). It makes no difference at density 256 and up, where a different error, falling as 1/√density, is left. My solver and my web program agree within statistical error, but nobody else has checked it. NUMERICAL.

## F3. Blurred noise over signal

New web program ([web.cpp](web.cpp)), whole causal region, no box or tube. All results are in [noise_table.txt](noise_table.txt).

**Density 1, switch half-way.** "Total" is the root mean square of (rule − true wave).

| | τ = 4 | 8 | 12 | 16 | 20 | 28 |
| --- | --- | --- | --- | --- | --- | --- |
| Webs | 1,000 | 400 | 400 | 200 | 200 | 100 |
| Frozen, noise | 0.25 | 0.23 ± 0.01 | 0.26 ± 0.01 | 0.66 ± 0.04 | 0.48 ± 0.03 | 0.75 ± 0.07 |
| Tester, noise | – | 0.21 | 0.24 | 0.79 | 0.69 (16 webs) | – |
| Step by step, noise | 1.4 | 5.2 | 21 | 410 | 660 | – |
| Tester | – | 5.0 | 19 | 520 | 780 | – |
| **Frozen, total error** | 0.40 | 0.66 | 0.85 | **2.5** | **1.1** | **1.2** |

**Higher density, and one longer run, switch half-way.**

| Density | τ | Webs | Frozen, noise | Frozen, total | Step by step, noise |
| --- | --- | --- | --- | --- | --- |
| 4 | 8 | 200 | 0.16 (tester 0.13) | 0.24 | 3.2 (tester 2.9) |
| 4 | 12 | 100 | 0.18 | 0.29 | 6.9 |
| 4 | 16 | 60 | 0.34 | 0.78 | – |
| 16 | 6 | 40 | 0.06 | 0.08 | 0.36 |
| 16 | 8 | 60 | 0.08 (tester 0.08) | 0.13 | – (tester 1.0) |
| 16 | 12 | 8 | 0.09 ± 0.02 | 0.13 | – |
| 1 | 36 | 17 | 0.70 ± 0.15 | 1.2 | – |

The last two rows rest on 8 and 17 webs, because the runs were stopped early. They're too few to sharpen anything, but they match the formula below (0.11 and 0.68).

**When does noise pass the signal?** To reach late times I worked out the main part of the blurred noise as an integral, with no webs ([blur_noise.py](blur_noise.py), [off_echo.py](off_echo.py)). It drops correlations between counts. With source and receiver scatter added where the switch is half-way, it's within about 30% of the webs wherever both exist.

| Density | Step by step | Frozen, switch at 3/4 | Frozen, switch half-way | Frozen, switch fixed at 6 |
| --- | --- | --- | --- | --- |
| 1 | before 4 | **about 22** (webs: 0.80 ± 0.06 at 20, 2.2 ± 0.3 at 30) | about 70 to 100 | Never, on average. Peaks near 0.9 at τ ≈ 24, then falls to about 0.2 |
| 4 | about 6 | about 45 (webs: 0.38 ± 0.06 at 20) | beyond 100 (0.45) | Never. Peaks near 0.4 |
| 16 | about 8 (tester) | beyond 80 (0.72) | beyond 100 (0.16) | Never. Peaks near 0.2 |

- **F3 passes at every density,** and I can now say by how much: about 5 times later at density 1, 7 times at density 4 and 10 times or more at density 16, in the least kind setting.
- **Blurred noise after a late switch has a floor too.** It falls about as 1/density, not to zero with time. So noise over signal still grows as τ^1.5 in the end if the switch keeps pace with the detector.
- **Noise isn't the first thing to go wrong.** For densities 1 to 16 the *average's* error passes the signal sooner than the noise does ([growth_avg.txt](growth_avg.txt): at about 15 for density 1 and 50 for density 16, with the switch at three-quarters). F3 alone hides that.

## Cheap rivals

Total error over signal on the same webs, switch half-way:

| Rule | Density 1: τ = 8, 12, 16, 20 | Density 4: τ = 8, 12, 16 | Density 16: τ = 8 |
| --- | --- | --- | --- |
| **Frozen** | 0.66, 0.85, 2.5, 1.1 | **0.24, 0.29**, 0.78 | **0.13** |
| Old mass kept, difference inserted | 0.50, 0.65, 0.92, – | 0.50, –, – | – |
| One kernel, average mass, no insertion | 0.54, 0.56, **0.84, 0.12** | 0.53, 0.53, 0.85 | 0.53 |
| Sender's label (mirror rule) | **0.46**, 0.57, 0.93, 0.30 | 0.20, 0.19, 0.52 | 0.11 |

- **Against the lazy rule (old mass kept): yes, it wins, but only from density 4 up.** At τ = 12 the averages' errors are 1.8 against 1.1 at density 1 (it loses), 0.42 against 0.75 at density 4, and 0.16 against 0.49 at density 16. At τ = 24 with density 16 it's 0.09 against 1.5. For the first 2/M or so after a switch the lazy rule stays ahead even at density 16.
- **Against one kernel with the average mass:** that rival is quieter everywhere, because it inserts nothing. But it's wrong in principle: its error stays at 0.4 to 1.3 of the signal however dense the points ([lazy.txt](lazy.txt)). At one moment it can look good by luck, as at τ = 20 here. For the drift it scores 0.23, 0.25 and 0.19 at density 1 and τ = 8, 12 and 16 (frozen: 0.96, 0.70 and 0.39), and 0.10 against 0.33 at density 4 and τ = 8. Averaged over a period, the frozen rule's average passes it for the drift between density 1 and 4.
- **So the rule earns its keep when mass × spacing is below about 0.7.** Above that, there's no reason to use it.

## Smaller corrections to the tester's report

| Says | Should say |
| --- | --- |
| "It passes all three tests for a switch and a drift" | Add: "at mass × spacing well below 1, and blurred". It does say so further down, but the first line gets quoted |
| "Noise can grow no faster than τ, at any density and in any frame" | Right, but the constant depends on density |
| "At density above 1 we never see it pass the signal" | It does. My formula puts it at τ ≈ 45 for density 4 if the switch comes at three-quarters. Not simulated |
| "The noise itself doesn't grow. It peaks... then falls" | True in those runs. For a late switch it falls to a floor, not to zero |
| "Keeping the old mass gives similar noise until about 15" | Agreed: 0.45, 0.39 and 0.86 against 0.23, 0.26 and 0.66 |
| "A correction to earlier reports" | "A condition that earlier reports left out" |

## A fair sentence

> In flat four-dimensional spacetime, there's a rule using only causal order and the local mass that lets one classical wave cope with a mass that switches once in time, or drifts steadily. Its average gets closer to the right one as the points get closer, and after a switch its noise can't grow exponentially. In our runs it's useful only when the mass is well below the grain scale and the source and detector are spread out, and its accuracy fades with time.

"It works in four dimensions" on its own is **not** fair. It's approximate, it fails at mass × spacing near 1, and it fails for a wall at rest.

## Limits of this check

- One pair of masses (mass squared 1 and 2), one blur, everything at rest, flat space, one classical wave.
- Beyond τ = 30 (one thin run at 36 apart) the blurred noise is a formula that drops some correlations, not a simulation.
- The drift's noise was only run to τ = 16. I didn't re-run the wall.
- I read Theorem 15 only far enough to check that its power of τ is right for four dimensions.
- At density 1024 the drift figure used a grid of 0.05/M, about a third of the spacing.
- Two slips of mine, both fixed: a one-sided sum at the switch (under 4% in the switch rows of `f1_main.txt`, `f1_wait.txt` and `f1_rivals.txt`; use `f1_switch.txt` instead), and averages whose window began before the switch. In `noise_table.txt` the "averaged" figure in each heading is for density 1 only.

## What this leaves open

- **Does the scaled link help elsewhere?** The wall at rest fails in four dimensions because the *average* grows. If the massless part drives that, this one-number fix might tame it.
- **Is there a rule that takes the best of both labels?** The receiver's label is good late and the sender's early. A symmetric rule, treating both ends alike, might have no light-cone floor at all.
- **How long does it stay accurate for small mass × spacing?** Error over signal looks like (mass × spacing)² times a slowly growing function of time. A proof would tell us whether it covers real particles.
