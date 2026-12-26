# Referee's report on break-t05-34

An AI agent wrote this on 26 December 2026. It had no part in the work. No specialist has read it.

## Verdict

**The main theorem holds. The step from it to "Gravity Probe B already excludes this" does not hold as worded.**

- I derived Theorem 1 on my own before opening the folder, then read the written proof line by line. Both work, and they use the same idea.
- The no-dragging result needs two more assumptions that the theorem doesn't make. "Excluded by Gravity Probe B" also needs a limit on the noise. That matters, because the headline is that the noise can be anything.
- The three corrections to wave 1 are right.
- Proposition 4 is true, but one line of its proof fails for a field with a constant random part. The fix is one sentence.
- An important earlier paper is missing. Pearle (1999) already said that spacelike noise causes collapse and timelike noise doesn't.

## Claim by claim

| Claim | Verdict | Label |
| --- | --- | --- |
| 1. Same trace, same law for every record | Holds | PROVED |
| 2a. Zero frame dragging | Holds if reworded | PROVED only with the extra assumptions below |
| 2b. Gravity Probe B excludes it, however noisy | Not shown, and wrong for large noise | FALSE as worded |
| 3a. Infinite noise isn't an escape | Holds, under the all-pairs assumption | PROVED |
| 3b. A trace-only metric can bend light by 4GM/b | Holds for one static star at first order | PROVED (idea KNOWN) |
| 3c. "Interference would never be seen" was too strong | Holds | PROVED |
| 4a. Invariant Gaussian noise can't be squared | True, needs a small repair and an exception | PROVED after the repair |
| 4b. A theory using matter's rest frame escapes | Holds, for prescribed sources with a start time | PROVED |
| Theorem 2 (one variable, log-integral test) | Holds, given Krein's theorem, which I didn't look up | PROVED, using a quoted theorem |

### Claim 1

**My derivation, made first.** At a fixed wavenumber k, traceless sources lose coherence only at |w| >= |k|. So the spectrum has a gap. A bounded function that vanishes for all late times and has a gap in its spectrum is zero. So no traceless source is at right angles to all later ones. Later sources can therefore cancel the price of any earlier one as closely as you like. A record finished before the later source acts can't have changed, so it never held anything.

**The written proof, step by step.**

- Step 1 follows. D can't be negative because a coherence is at most 1.
- Step 2 follows. I checked the four-term formula for box^2 b by hand. The symmetry step is wave 1's Lemma 2. I re-read it and it is right.
- Step 3 follows.
- Step 4 follows. I tried to break it, because real sources often span less than complex ones. That isn't a problem here. The space H is the complexification of the real sources, so taking the real part never raises D.
- Step 5 follows. A record that is later overwritten is no way out, because the total size of the off-diagonal part can't grow under legal evolution.
- "Weak sources" follows.

**A number.** My own code, with a different spectrum and method, gives leftover coherence loss of 0.47, 0.30, 0.054 and 0.016 after later sources lasting 4, 8, 16 and 32 (units of 1/k). Without a gap it stays at 0.98. The later source needed grows from about 3 to about 80,000 times the first. (NUMERICAL)

### Claim 2

**What the theorem gives.** Add a steady rotational momentum flow with no energy density or stress. That is conserved and traceless. So the planet's spin can't show up in the law of any record.

**What is missing.**

1. *A spinning planet isn't covered directly.* Total angular momentum is conserved, so a source of compact support has none. The spin has to be balanced far away and switched on long ago. PROOF.md section 4 says this is done "as in wave 1". But wave 1 argued that no signal from the far cut arrives in time, which is causality at light speed. Section 1 here assumes only causality in time. The switch-on stress also reaches outside the planet, so the theory must forget old transients. Neither assumption is stated.
2. *"Average drag" may not exist.* The theorem allows noise with no mean. The mirror argument also needs the response to have no preferred direction, which isn't among the assumptions of Theorem 1. The safe wording is that the law of the drift doesn't depend on the spin.
3. *One measurement of a noisy quantity isn't an exclusion.* With noise on the yearly drift of size s, the distance from zero is 37.2 / sqrt(7.2^2 + s^2) standard deviations. That is 5.2 for s = 0. It falls below 95% confidence once s passes about 17.6 mas/yr, and below 5 sigma once s passes about 1.9 mas/yr. (NUMERICAL, assuming the noise is Gaussian and shared by all four gyroscopes. Independent noise would be easier to exclude.)

The experiment's figures are quoted correctly: -37.2 ± 7.2, with -39.2 predicted ([1105.3456](https://arxiv.org/abs/1105.3456), abstract). A second, independent test would help. [1603.09674](https://arxiv.org/abs/1603.09674), eq (1), reports 0.994 ± 0.05 of Einstein's value from satellite orbits. Two agreements in sign and size are hard to blame on noise, but nobody has done that sum here.

**In fairness**, the folder's README says only that the probe "measured it". The stronger wording is in the claim I was given.

### Claim 3

- (a) Right. "Infinite noise" is closed only for theories that meet the all-pairs bound and are causal.
- (b) Right. My own integral gives 4GM/b. The metric needs a direction, n, that is undefined where the gradient vanishes, such as at the centre of a star. It is an example, not a theory. Eq (27) of [1212.0770](https://arxiv.org/abs/1212.0770) is the Schwarzschild metric, as stated.
- (c) Right.

### Claim 4

**The square.** The proof says that an invariant spectrum "not concentrated at p = 0" gives zero to every line through 0. That fails if there is also a lump at p = 0, meaning a random constant added to the field. Pairs made of that lump and any q then lie on one line and have finite, non-zero measure. *Repair:* split off the lump and run the proof on the rest. The variance is a sum of positive parts, so it is still infinite. A field that is only a random constant is a real exception, and the claim must say so.

**The escape.** Right. Two histories that differ by a compact source always have the same total momentum, so decoherence is finite for all of them. The theory escapes only because the price depends on the pair, through the shared rest frame. The start surface does pick a frame, as the proof admits.

`verify.py` tests less of this than its headings suggest. "The table of coherences is positive" uses random points, not the theory.

## Is the assumption natural, or does it contain the answer?

**Partly both.**

- *At spacelike momentum it nearly contains the answer.* A finite, positive, invariant price on conserved tensors must ignore everything but the trace there. That was published in 2022.
- *At timelike momentum it doesn't.* Killing the response there needs the new argument about later sources.
- *"Every pair" does heavy work.* The cancelling source is huge, finely tuned and needn't be possible matter. A theory that promises finite decoherence only for sources with positive energy isn't covered by this proof. The README lists the size of the source as a limit, but doesn't say that this is a way out. It should.

**Which published theories satisfy it?** Around flat space, I found only trace-only ones. That is the g g choice of noise in [2302.07283](https://arxiv.org/abs/2302.07283), before eq (26), and the Nordström theory in [2401.05514](https://arxiv.org/abs/2401.05514), eq (20), at lowest order. The second says it "does not predict the bending of light". So the theorem excludes no published theory that claimed to reproduce Einstein's equations while meeting the assumption.

## Faults to fix

1. **README, "The short answer" and "So frame dragging ... is the safer test".** Say that Gravity Probe B excludes this class only if the noise in a gyroscope's yearly drift is small.
2. **PROOF.md section 4, last paragraph.** Add light-speed causality, fading memory of the switch-on and no built-in direction. Or say only that the law doesn't depend on the spin.
3. **PROOF.md section 5.** Split off the lump at p = 0. State the random-constant exception in README claim 4 in plain words.
4. **README table, row 2 (timelike-only noise).** The paper offers two versions, "either fixing" the vector modes "or setting it free" (section IV). The row covers only "free". "Fixing" them would mean infinite decoherence, which is an escape. The words "infinite diffusion in that region" are also about the vector mode, not spin-2 as a whole.
5. **README, "What a sensible physicist might not grant".** Add matter with positive energy only.
6. **README, "Earlier work".** Add Pearle, below, and 2302.07283.

## Earlier work

I searched the web and arXiv on 26 December 2026. The terms covered covariant classical-quantum no-go results, recoherence and records, Reeh-Schlieder with classical random fields, spectral gaps and Szego, relativistic collapse with spacelike or timelike noise, and postquantum gravity in 2026.

| Paper opened | What it has | What is left |
| --- | --- | --- |
| [Pearle, quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046), abstract and section I | Relativistic noise with any spectrum. "It is spacelike components which are responsible for collapse"; timelike ones excite the vacuum. Lowest order, for a scalar coupling. **Missed by the author.** | The proof from causality, for any record. The trace result. |
| [Bednorz and Belzig, 2203.13187](https://arxiv.org/abs/2203.13187), section II.A, eqs (6) to (10) | The symmetry step, "just assuming invariance and positivity". Used for quantum vacuum noise. | Decoherence, records, timelike momentum. |
| [Oppenheim and Sajjad, 2605.05375](https://arxiv.org/abs/2605.05375), sections II and IV, appendix C | The sign problem in one local model, and the options: infinite diffusion, infinite decoherence, a preferred frame or timelike noise only. | A theorem for all invariant kernels. |
| [Oppenheim and Weller-Davies, 2302.07283](https://arxiv.org/abs/2302.07283), eqs (25) to (27) | The trace-only choice, and calls getting the rest of Einstein's equations "the challenge". | A reason it can't be done with finite, invariant decoherence. |
| [Unruh, 1110.2199](https://arxiv.org/abs/1110.2199), abstract | Lost coherence that was never really lost. | Its use as a proof that there is no record. |
| [Strasberg and others, 2601.19703](https://arxiv.org/abs/2601.19703), abstract | Links decoherence, recoherence and records in decoherent histories. | Nothing on relativity or gravity in the abstract. |

I found no earlier example of Theorem 1. The density step is a classical cousin of the Reeh-Schlieder theorem, as the author says.

## What I ran, and what I didn't check

- `scripts/verify.py` passes in about 17 seconds. The README's figures match its output (1.0000248, 1.1e-9, 19% at 20/k, 4% at 60/k).
- `python referee/check.py` takes a few seconds. It shares no code with the author's.
- I didn't look up Krein's or the Riesz theorem in a textbook. I used them as I know them.
- I re-read only wave 1's Lemmas 1 and 2 and its ring construction. I didn't re-check the proof of A4, or section 7's verdicts on it.
- In the table of theories, I opened 2605.05375, 2302.07283, 2401.05514 and 1212.0770. I didn't check the other rows.
- I read the parts of papers named above, not every page.
