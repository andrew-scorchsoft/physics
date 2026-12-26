# Referee report on the "one pulse" claims

Written by a fresh agent on 26 December 2026, given only the claims. Section 1 was written before I opened `PROOF.md`, `README.md` or the authors' scripts. I did not look at any strain data, `tester/` or `results/on_source.json`.

## 1. My own derivation, before reading the authors'

Take a horizon with one incoming and one outgoing wave, measured at one fixed reference plane. Its reflection is `R(w)`, causal and with `|R| <= 1`.

- **Spacing and delay.** The first law at fixed `m` gives `w_n = m Omega + n D` with `D = alpha kappa / (8 pi)`. So `T = 2 pi / D = 16 pi^2 / (alpha kappa)`. This agrees. The `m Omega` offset only puts a constant phase on the pulse.
- **Exactly periodic `R`.** It is a sum of pulses at `0, T, 2T, ...`. "Nothing before T" only removes the pulse at 0. It does not remove those at `2T, 3T, ...`. For example `R = q (q-a)/(1-a q)` with `q = exp(i(w - m Omega)T)` is causal, lossless and periodic, returns nothing before `T`, and gives many pulses. So one pulse needs more than even spacing.
- **What gives one pulse.** Lines with equal strengths and equal widths `G` (full width), all in one channel, running from minus to plus infinity. Then `C = g (1+q')/(1-q')`, with `q' = q exp(-pi G/D)`, and `R = (1-C)/(1+C) = (p - q')/(1 - p q')`, with `p = (1-g)/(1+g)`. No prompt pulse means `g = 1` and `R = -q'`: one pulse. The half weight at `t = 0` is what cancels the prompt reflection.
- **Bound.** The first two pulses are `p` and `-(1-p^2)` times the decay. The smallest possible larger one is where `p = 1 - p^2`, so `p = 0.618`. This agrees for equal sharp lines. My sum over 40,001 lines followed by an FFT gives 0.6181 at `g = 0.236`.
- **Coherence.** With `G` the full width of the *line*, the amplitude falls by `exp(-pi G/D)` in one period. If the *levels* each have width `G` and the line joins two of them, the line is `2G` wide and the factor is `exp(-2 pi G/D)`. The quoted 91% and 44% use the second (the first gives 95% and 67%).
- **The line at `n = 0`.** The comb needs a line at `w = m Omega`, where the area does not change, and lines below it. For alpha = 8 pi the (2,2) ringdown sits 0.65 of the way from `n = 0` to `n = 1`, so it matters whether that line exists.
- **Reference plane.** `T` counts from the plane where the horizon's response is defined. If the response sits a Planck length outside the horizon, light needs about 290 ms more for the round trip at 67.9 solar masses. Absorption lines alone cannot fix this, because extra travel time changes only the phase of `R`.

## 2. After reading the authors' files

Scripts: `scripts/referee_own.py`, `scripts/referee_zero_line.py`, `scripts/referee_blur.py`. I also reran `verify.py` in a scratch copy. Its checks pass up to the one that needs `residual_8pi.csv`, which I hadn't copied.

### Claim 1: the algebra holds, but the proof is not complete. Status should drop from PROVED

**The gap.** Theorem 2 needs `Y = 1 + 2z + 2z^2 + ...`. As a comb, that has an equally strong line at every whole number `n`, including `n = 0`, where the area does not change and `w = m Omega`. Lemma 1 gets `Y` from the Kubo formula with `V = dx/dt`, in the frame turning with the horizon. In that frame the matrix element is `V_ab = i (E_a - E_b) x_ab / hbar`. **This is zero when the two levels have the same energy.** So the `n = 0` line has zero strength for any ordinary (bounded) `x`.

A quick way to see the clash: the integral of `Y` over one period is `<[x(T), x(0)]>` up to a constant, and that is zero if `x` comes back to itself. The theorem needs it to be 2. So "nothing returns before T" cannot be met by evenly spaced levels coupled this way. The theorem's two assumptions contradict each other unless one more is added.

`comb.py` does not catch this, because it puts the `n = 0` line in by hand.

**How much it matters.** I removed that one line and sent in a (2,2) ringdown at GW250114's mass and spin. Two methods (time stepping, and FFT at complex frequency) agree to three figures:

| Step | Line at `n = 0` | Back before T | Back from T to 2T |
| --- | --- | --- | --- |
| 8 pi | present | 0.00 | 0.99 |
| 8 pi | **absent** | **0.72** | **0.70** |
| 20.7 | absent | 0.67 | 0.73 |
| 4 ln 2 | present | 0.00 | 1.00 |
| 4 ln 2 | absent | 0.28 | 0.96 |

(Root-mean-square share of the amplitude, sharp lines.) Something large still returns at `T`, so the idea survives. "One pulse", "the same share at every frequency" and "nothing before T" do not, and 8 pi is hit hardest.

What would fix the proof: assume the line at zero area change exists with the same strength as the others. Agullo et al. do list a `Delta N = 0` line, but they do not give its strength. A coordinate that can drift without limit (as a classical horizon's strain can) also supplies it, but then its own energy levels need a reason to stay evenly spaced.

The rest I checked and accept:

- The half weight at `t = 0` is right for exactly periodic, two-sided lines.
- The `m Omega` offset is a constant phase. The published search leaves that phase free, and its own factor `exp(i k_H dt)`, with `k_H = w - m Omega`, has the same form.
- Spin changes move all the lines together, and a slow drift of the spacing moves `T` without spreading the pulse. A 1% mass change is safe.
- The unequal-strength cases I tried in section 1 (`R = q(q-a)/(1-aq)`) have their levels off the comb, so they are not counterexamples to the theorem as worded.

### Claim 2: holds with fixes

The bound and the wide-line version check out on 40,001 summed lines. It inherits the `n = 0` assumption.

### Claim 3: holds

Multiplying `R` by a pure delay keeps the absorption and moves the return. The counterexample is sound. It also shows the reverse: a measured comb of absorption lines cannot tell you the delay.

### Claim 4: the arithmetic holds, the label and the choice of widths need fixes

- I get 9.88 ms and 89.6 ms, with 91% and 44%.
- 0.13 and 0.015 are the widths of the **levels**, not the lines. The loss factor used, `exp(-2 pi G/D)`, is right only for that reading. For a line of full width 0.13 it would be `exp(-pi G/D)`, or 67%.
- The widths are not agreed. Coates, Völkel and Kokkotas (1909.01254, eq. 13 and 25, fig. 1) give a ratio of `(9 pi / 20 alpha^2) F(a)`, with `F` about 3.5 to 5.5 for spins 0.6 to 0.8. With `F = 4.5` (my reading of the figure at 0.67, and `r = 1`), 4 ln 2 has a ratio of **0.83, not 0.13**, and returns **0.5%, not 44%**. They call their zero-spin width a likely overestimate, and 2007.13761 calls its own an upper bound, so neither settles it. The README cites 1909.01254, but its "widest lines" column does not cover it.

### Claim 5: fails as worded

The template does transfer in form: constant share, free phase, first return only, power mostly above 250 Hz, delays 12 to 300 ms. The range of steps does not, for two reasons.

1. **The mirror's depth.** The search's delay is `dt = -2 r*`, the full round trip from the barrier (its eq. 3). For a ladder at depth `r*` the delay is `T - 2 r*`. The paper puts a surface one Planck length out at 292 ms. With the ladder there, the delays are 302 ms (8 pi), 304 (20.7), 312 (4 pi), 337 (8 ln 2), 348 (4 ln 3) and 382 ms (4 ln 2). **All are outside the window, so nothing from 2.7 to 20.7 is excluded.** Steps above about 31 are inside it instead. The original echo proposal (1902.10164, sections 1.2.1 and 3) does include this travel time. The claimed range needs a ladder that answers from the barrier side of about 10^11 Planck lengths for 4 ln 2, and about 3 Planck lengths for 20.7. The README's remark that the window "still covers most of that range" hides that the natural case is outside it.
2. **The widths.** With the 1909.01254 widths, the return drops below 5.9 to 7.7% for steps under about 3.8 to 4.0. So 4 ln 2 is not excluded.

If the evenly spaced levels belong to the whole hole as seen from the barrier, `T` is the full delay and the claim stands. But then the wave comes back long before it could have reached a Planck-scale surface, and that must be said.

### Claim 6: holds with fixes

- The single-oscillator result is an identity, not a finding. The commutator of an oscillator's position is a plain number, so no drive can change it.
- "Random couplings between hidden states" is not the cause. With **one** state per level and random couplings, the return is lost just as fast. I used 25 levels, so the ends are not reached. After about one level moved, the response one period later has a similarity of 0.0 (one state) and -0.2 (24 states) with the first, averaged over 6 cases.
- The return is not weaker, it is garbled: its size stays at 0.9 to 1.2 of the original.
- An intermediate case matters. A large spin (`J = 20`), which is not an oscillator and has no hidden states, keeps a similarity of 1.00 after moving 6 levels, though the size falls to 0.76.

### Is the merger a weak push?

No. About 10^77 quanta fall in, so linear response is an extra assumption with no support in the toy models except for an oscillator. The authors say this openly. It should be in the title or first line of anything published.

## 3. Fixes I would require, word for word

1. **PROOF.md status, and README table row 1.** Replace "PROVED" with: "PROVED only if the comb includes a line at zero area change (`w = m Omega`) as strong as the others. For evenly spaced levels coupled through a bounded coordinate that line has zero strength, and part of the wave then comes back before T."
2. **README, the main clash.** Replace "Coherent steps from 2.7 to 20.7 Planck areas clash with a published limit" with: "If the ladder answers from close to the light ring, so that travel time adds nothing, coherent steps from about 4 to 20.7 Planck areas clash with a published limit. Below 4 it depends on which published line widths you use, and 4 ln 2 is not safely excluded. If the ladder sits a Planck length outside the horizon, travel adds 292 ms, every one of these returns falls after the search ends at 300 ms, and none is excluded."
3. **README, weak point 3.** Delete "The published window still covers most of that range."
4. **Width column.** Label it "level width over spacing", and add a row from 1909.01254: "4 ln 2: 0.6 to 1.0, return 2% or less".
5. **Toy model.** Replace "Random links between hidden states" with "Random links between levels, with or without hidden states". Replace "died" with "no longer matched the original". Say that the oscillator result is an identity.
6. **PREDICTION.md for 8 pi.** Add: "This assumes the line at zero area change, and no travel time. Without that line about 0.7 returns before 9.9 ms and 0.7 after." A silent result at 9.9 ms then excludes less than it says. If the search has already run, add this as a dated note and leave the original text alone.

## 4. Earlier work

Searched on 26 December 2026: arXiv listings, INSPIRE's most recent citing papers (up to 30 each) for 1902.10164 (137 in all), 2007.13761 (114), 2201.03245 (23), 2612.07567 (0) and 2610.12429 (1), Zenodo, and the web. I found no earlier example of a limit on evenly spaced horizon levels drawn from 2610.12429 through a comb's delay.

- **Zhang and Liu, 2612.07567:** has the recurrence (Lemma 1), including `T = 16 pi^2/alpha` in boost time. The authors credit it.
- **Afzelius and Simon, 1004.2469, and 0805.4164:** a matched comb absorbs everything and re-emits after `2 pi`/spacing. Theorem 2 is close to a one-port version of this. Credited, but the README should say so beside the theorem, not only lower down.
- **Liu, Zenodo 24076219, section VII:** states the tension with 2610.12429 for a horizon that reflects between narrow lines. Credited and quoted fairly. There is an earlier-numbered copy, 23970715.
- **Deppe and others, 2411.05645, eq. 3 and 4 (not credited):** already use a reflectivity periodic in frequency for area quantisation, and take the delay from travel time to a shell. It should be cited, as it makes the opposite choice about where the delay comes from.
- **Chakravarti, Ghosh and Sarkar, 2112.10109 (not credited):** echoes from uneven area steps, with one author in common with 2610.12429.

## 5. Verdicts

| Claim | Verdict |
| --- | --- |
| 1 | Holds with fixes: needs an extra assumption that the usual coupling breaks |
| 2 | Holds with fixes: same assumption |
| 3 | Holds |
| 4 | Holds with fixes: numbers right, widths mislabelled and disputed |
| 5 | **Fails as worded** |
| 6 | Holds with fixes: wrong cause, and half of it is an identity |

**A paper?** Not yet. The useful core is "a coherent comb looks like a delayed mirror, so mirror searches test it". That could be a short note once the zero line is dealt with, the depth of the ladder is a stated variable with an exclusion plot in step size against depth, and both sets of widths are shown.

**What would change my mind:** a horizon model with evenly spaced levels that gives a zero-area line of equal strength, or an argument that the levels belong to the whole region inside the light ring, so that `T` already includes the travel time.

**What I did not check:** the signal-to-noise conversion in 2610.12429, the authors' residual test for 8 pi, their Hawking-rate calculation beyond rerunning it, and anything using detector data. The enhancement factor from 1909.01254 was read off a figure.
