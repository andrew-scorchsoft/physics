# Can gravity be classical and still respect relativity?

**Question (T05-34).** Suppose gravity is a classical, noisy field acting on quantum matter. Can such a theory obey relativity exactly, give Newton's attraction, and not heat everything up without limit?

> [!NOTE]
> **Three remarks on this page were wrong. Corrected on 26 December 2026,** after [wave 2](../../wave-2/break-t05-34/README.md) set out to break this result. The theorems stand.
>
> 1. "Infinite metric noise is an escape on paper." **FALSE** if every pair of sources keeps some coherence, set by one finite, relativistic rule (R82).
> 2. "It can't bend light" needs the average response to be linear. A known noise-free scalar theory bends light just as Einstein's does. Frame dragging is the safer test, but Gravity Probe B rules out only the quieter theories.
> 3. Infinite decoherence "would wipe out matter-wave interference" only if decoherence depends on nothing but the difference between the two histories.
>
> Jumpy noise and the expanding universe, listed as open here, are now mostly closed too (R83, R84).

## The short answer

**Yes for a very simple kind of gravity, no for Einstein's kind.** So the claim we set out to test is wrong as written, but a sharper one holds.

- A classical gravity that responds only to one number at each point (the "trace" of matter's energy, momentum and stress) can do all three. We give an explicit example.
- That's as far as it goes. If such a field treats all steadily moving observers alike, with a finite amount of noise, it can't drag space around a spinning planet, can't bend light and can't carry the gravitational waves we detect.
- So, for weak gravity, the real choice isn't heating against Newton. It's **exact relativity or Einstein's gravity**: a classical metric with finite noise and finite decoherence can't have both.

**Why, in plain English.** Put a ring in a superposition of spinning left and spinning right. Both versions weigh the same, but their spin drags space in opposite directions. If gravity is classical, it records which way the ring spins, and that record must destroy the superposition at some positive rate. Relativity fixes how that rate depends on mass, mass flow and stress. Apart from the trace, the flow and stress terms come with opposite signs, like time and space in Minkowski's metric. The only way neither rate is negative is for both to be zero. No lost superposition means no record, and no record means no dragging.

Quantum gravity escapes. A quantum field can carry a static force without leaving a record.

## The exact claims

All proofs are AI-written, and **no specialist has read any of them**. Two AI referees have each checked part.

- The first checked A, the original A1, and most of B and C. We made its fixes and rewrote A1.
- The second checked the new A1, and A4, taking A as given. Both held, with fixes. It found a real gap in the proof of A4 for theories with a start time, and showed how to fill it. It also found that we had overstated what A1 says about spinning rings and light.
- **Not checked by any referee:** our fixes from either round, including the version of that gap-filling now in the proof. Neither report mentions A2.

**A. PROVED.** Take a classical-quantum theory of a linearised metric around flat space, with any memory. Suppose:

- its decoherence kernel is finite, and unchanged by translations, rotations and boosts
- the metric has finite noise, which may grow like a power of time
- the response is unchanged by translations.

Then the metric doesn't respond at all to conserved, traceless sources at spacelike momentum. [Proof](PROOF.md#3-theorem-a-classical-spin-2-forces-cant-be-lorentz-invariant)

**A1. PROVED.** If the response is also causal, only the trace of the stress tensor affects the mean metric, at any momentum. If it's Lorentz invariant too, the mean metric that matter produces is conformally flat, so matter doesn't bend light. The noise itself needn't be Gaussian or Lorentz invariant. Strictly, this is about sources that are limited in space and time. A steadily spinning ring or a steady star is treated as one by putting whatever balances its spin or mass too far away to matter.

**A2. PROVED.** A classical electromagnetic field of this kind has no Coulomb force. The same lemma stops any finite set of components from decohering at spacelike momentum unless boosts leave them alone. We've only written out the consequences for vectors and two-index tensors.

**A4. PROVED.** Allowing infinite decoherence doesn't help. Keep the other assumptions of A and A1. If decoherence is finite for even one compact source with a spin-2 part (defined in the proof), the conclusion of A1 still holds: only the trace counts. The alternative is infinite decoherence for every such source. That is consistent on paper, but it would wipe out matter-wave interference, which is seen. This assumes Gaussian noise. If the theory has a start time, it also assumes a mild continuity condition (lower semicontinuity).

**B. FALSE: the registry claim.** [Example B](PROOF.md#4-the-scalar-analogue) is an invariant scalar theory with no preferred frame, steady finite noise, finite heating of a free particle, and a 1/r force over any range of distances you choose.

**C. PROVED, for a scalar field.**

- If Newton's law holds down to zero distance, the heating is infinite. So the registry claim is true in that narrower form.
- An invariant field whose noise is steady in time can't carry an exact 1/r force out to infinity.
- If the scalar couples to massless quanta at every energy, it can't have both a 1/r tail and a vacuum that doesn't glow.

## What each scalar example can't do

| | Force | Noise | Catch |
| --- | --- | --- | --- |
| Example A | Exact 1/r at long range | Grows with time | Must start at some moment. The laws treat all observers alike, but the state of the field doesn't. |
| Example B | 1/r between two chosen lengths | Steady | The force dies away beyond the longer length. |

By claim C, no example can do everything.

## What it means

- **For unification.** It narrows the ways to avoid quantising gravity. Within linear response, you must break exact Lorentz symmetry, let the noise or the decoherence be infinite, or let the noise depend on the matter or on extra fields that pick out a direction. It doesn't show that gravity is quantum.
- **For the postquantum programme.** Oppenheim and Sajjad found this sign problem in their own local model. One repair they mention is to keep only timelike momentum. They already suspected trouble with that for slow matter. Theorem A shows that it fails for the full spin-2 field when noise and decoherence are both finite. Their other repair, a preferred frame, isn't touched.
- **Against data.** Pure trace gravity bends no light. Will's review quotes gamma - 1 = (2.1 ± 2.3) x 10^-5 from Cassini, while a trace-only theory has gamma = -1. Gravity Probe B measured frame dragging of -37.2 ± 7.2 milliarcseconds a year, where a trace-only theory gives none.

## Limits

- It's a statement about linear response around flat, empty space. Curved backgrounds aren't covered.
- It covers non-linear theories only if their weak-source limit has the assumed form. A theory whose spreading noise spoils the symmetry of empty space is outside it.
- Decoherence must grow like the square of a weak source. Gaussian noise does this. "Jumpy" noise, with finite decoherence that grows more slowly than the square, isn't covered.
- Noise that follows the matter's own motion, or an extra "aether" field, is an escape. So are fields with infinitely many components.
- Infinite metric noise is an escape on paper, but matter would then be shaken infinitely hard.
- Infinite decoherence for every spin-2 difference is also consistent on paper. Observed interference is what rules it out, not the theorem.
- The scalar examples have an invariant length below which Newton's law fails. Some readers may call that a cut-off. It isn't a preferred frame or a frequency cut-off.
- The examples are existence proofs, not proposals for nature.
- The heating and vacuum results are lowest order in the coupling.

## Check it

```bash
python scripts/verify.py
```

It takes about six seconds and needs NumPy, SciPy, SymPy and mpmath. It does the group theory exactly, repeats it with finite boosts, runs the spinning ring through a published kernel, and tests both scalar examples. Planted failures and a planted success are included. The measure-theory steps in PROOF.md are checked by hand only.

The second referee's script, `python scripts/referee2/check_a1_a4.py`, takes a few seconds and shares no code with ours.

## Closest earlier work

**The key symmetry step was already published.** Bednorz and Belzig (2022) show, "just assuming invariance and positivity", that the noise of a conserved tensor at spacelike momentum keeps only its trace. Oppenheim, Russo and Weller-Davies (2024) state, without proof, that a positive local kernel can't capture the rest of Einstein's equations.

What we add is the step from noise to force: apply the symmetry result to decoherence, for all kernels with memory, and use the trade-off and causality to show that the response vanishes too. We found no earlier example of that general statement. We searched arXiv and the web on 2026-12-26, with the terms in [LOG.md](LOG.md). Our first two passes missed the 2022 paper, so another miss is quite possible.

| Paper | What it has | What this adds |
| --- | --- | --- |
| [Bednorz and Belzig, 2203.13187v2](https://arxiv.org/abs/2203.13187) | Section II.A, eqs (5) to (10): the symmetry and positivity argument for vectors and symmetric tensors, used for vacuum noise. | Decoherence instead of noise, and the link to a classical force. |
| [Oppenheim, Russo and Weller-Davies, 2401.05514v1](https://arxiv.org/abs/2401.05514) | Before eq (19): a positive D0 "capturing the transverse part of the Einstein equations is not possible in Lorentzian signature". Trace-only fallback. Nordström gravity "does not predict the bending of light". | A proof, kernels with memory, and the response. |
| [Oppenheim and Sajjad, 2605.05375v2](https://arxiv.org/abs/2605.05375) | Spin-2 noise of one local kernel is positive only for timelike and null momentum. "Re-coherence is favored" in the vector sector. Infinite decoherence is named as an option in section II. | All invariant kernels, and the response. |
| [Oppenheim and Weller-Davies, 2302.07283v3](https://arxiv.org/abs/2302.07283) | Near eq (27): kernels with memory "may have an advantage in terms of suppressing heating and diffusion". Recovering all of Einstein's equations is "the challenge". | Memory does cure heating for a scalar. It can't rescue spin-2. |
| [Grudka and others, 2402.17844v3](https://arxiv.org/abs/2402.17844) | Calls the spin-2 correlation "overall ... positive and semi-definite". Also says D0 "is not positive semi-definite" and that its negative directions "appear benign". | The correlation is positive at timelike momentum, not at spacelike. |
| [Hirotani and Matsumura, 2603.29230v2](https://arxiv.org/abs/2603.29230) | Two covariant spin-2 models, eqs (32) to (34) and (38) to (39). | The first isn't positive at spacelike momentum. The second has no noise there, so it can't meet the trade-off for a static field. |
| [Carney and Matsumura, 2412.04839v1](https://arxiv.org/abs/2412.04839) | A scalar mediator with constant kernels. | Scalar kernels that depend on momentum. |
| [Gundhi, Diosi and Carlesso, 2507.06954v2](https://arxiv.org/abs/2507.06954) | Invariant scalar noise with memory and finite heating, but no force. | A force and the trade-off. |
| [Pietsch and others, 2605.12172v1](https://arxiv.org/abs/2605.12172) | Mass currents in a hybrid model. Its positivity condition uses "the 4 x 4 identity matrix". | That matrix picks out a frame, which is the kind of price the theorem demands. |
| [Diosi, 2404.07723v2](https://arxiv.org/abs/2404.07723) | Memoryless hybrid noise diverges in relativity. | Memory doesn't rescue spin-2. |

**In fairness.** Oppenheim and Sajjad say it "is not fully clear" how to handle the vector sector, and they note that a preferred frame need not conflict with current Lorentz tests. Grudka and co-authors warn that their theory "may no longer be covariant". Hirotani and Matsumura say they "do not verify" the trade-off for their non-local kernels.

**What would change our mind.** A finite, positive, boost-invariant decoherence kernel that gives a non-zero rate for the spinning ring, a gap in section 3 of the proof, or an earlier paper with the same theorem.

Data quoted from [Will's review, 1403.7377](https://arxiv.org/abs/1403.7377) and [Gravity Probe B, 1105.3456](https://arxiv.org/abs/1105.3456). Both were opened.

## Files

- [PROOF.md](PROOF.md): the proofs.
- [REFEREE.md](REFEREE.md): the first referee's report, on the version before its fixes.
- [REFEREE-2.md](REFEREE-2.md): the second referee's report, on A1 and A4 before its fixes.
- [LOG.md](LOG.md): what happened, in order.
- [DEAD-ENDS.md](DEAD-ENDS.md): what didn't work.
- `scripts/verify.py`: the checks. `scripts/referee/` and `scripts/referee2/`: the referees' own.
