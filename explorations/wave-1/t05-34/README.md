# Can gravity be classical and still respect relativity?

**Question (T05-34).** Suppose gravity is a classical, noisy field acting on quantum matter. Can such a theory obey relativity exactly, give Newton's attraction, and not heat everything up without limit?

## The short answer

**As first stated, the claim is wrong. The reason is more interesting than the claim.**

- A classical *scalar* gravity can do all three. We give explicit examples.
- But scalar gravity is all you can get. In this class of theories, a classical field that treats all moving observers alike can't bend light, can't drag frames around a spinning planet and can't carry tensor gravitational waves.
- So the real choice isn't heating against Newton. It's **relativity or Einstein's gravity**: a classical metric in this class can't have both.

**Why, in plain English.** Put a ring in a superposition of spinning left and spinning right. Both versions weigh the same, but their spin drags spacetime in opposite directions. If the metric is classical, it records which way the ring spins, and that record must destroy the superposition at some positive rate. Relativity fixes how that rate depends on mass, mass flow and stress. For the spin-2 part, the flow and stress terms come with opposite signs, like time and space in Minkowski's metric. The only way neither rate is negative is for both to be zero. No lost coherence means no record, and no record means no frame dragging.

Quantum gravity escapes. A quantum field can carry a static force without leaving a record.

## The exact claims

**A. PROVED (AI-written proof, not reviewed by a specialist).** Take any classical-quantum theory of a linearised metric around flat space, with any memory. Suppose its decoherence kernel is unchanged by translations, rotations and boosts, and the metric has finite noise (it may grow like a power of time). Then the metric doesn't respond at all to conserved, traceless sources at spacelike momentum. If the response is also causal and Lorentz invariant, its whole spin-2 part is zero, and only the trace of the stress tensor gravitates. The noise itself needn't be Gaussian or Lorentz invariant. [Proof](PROOF.md#3-theorem-a-classical-spin-2-forces-cant-be-lorentz-invariant)

**A2. PROVED, same proof.** A classical electromagnetic field of this kind has no Coulomb force. Of the force carriers with finitely many components, only spin-0 can be classical in this sense.

**B. FALSE: the registry claim.** Explicit invariant kernels give a 1/r force and finite heating of a free particle, with no preferred frame. [Two examples](PROOF.md#4-the-scalar-analogue)

**C. PROVED, in the scalar analogue.**
- If Newton's law holds down to zero distance, the heating is infinite. So the registry claim is true in that narrower form.
- A classical field whose noise is steady in time can't carry an exact 1/r force out to infinity. Its noise would grow for ever.
- If the scalar couples to massless quanta at every energy, it can't have both a 1/r tail and a vacuum that doesn't glow (lowest order only).

## What it means

- **For unification.** It narrows the ways to avoid quantising gravity. Within linear response, you must break exact Lorentz symmetry, let the noise be infinite, or let the noise depend on the matter or on extra fields that pick out a direction. It doesn't show that gravity is quantum.
- **For the postquantum programme.** Oppenheim and Sajjad (September 2026) found this sign problem in their own local model. They listed two repairs: a preferred frame, or a kernel "restrict[ed] ... to time-like p". Theorem A closes the second for the full spin-2 field: with no decoherence at spacelike momentum, there's no spin-2 response either.
- **Against data.** Pure trace gravity bends no light. Will's review quotes gamma - 1 = (2.1 ± 2.3) x 10^-5 from Cassini, while a trace-only theory has gamma = -1. Gravity Probe B measured frame dragging of -37.2 ± 7.2 milliarcseconds a year, where a trace-only theory gives none.

## Limits

- It's a statement about linear response around flat, empty space. Curved backgrounds aren't covered.
- It covers non-linear theories only if their weak-source limit has the assumed form. A theory whose spreading noise spoils the symmetry of empty space is outside it.
- Noise that follows the matter's own motion, or an extra "aether" field, is an escape. So are fields with infinitely many components.
- Infinite metric noise is an escape on paper, but matter would then be shaken infinitely hard.
- The scalar examples have an invariant length below which Newton's law fails. Some readers may call that a cut-off. It isn't a preferred frame or a frequency cut-off.
- The examples are existence proofs, not proposals for nature.
- The heating and vacuum results are lowest order in the coupling.

## Check it

```bash
python scripts/verify.py
```

It takes about five seconds and needs NumPy, SciPy, SymPy and mpmath. It does the group theory exactly, repeats it with finite boosts, runs the spinning ring through a published kernel, and tests both scalar examples. Planted failures (white noise, and Newton's law at all scales) and a planted success (timelike momentum) are included.

## Closest earlier work

Searched on 2026-12-26, with the search terms listed in [LOG.md](LOG.md). A search that finds nothing doesn't prove a result is new.

| Paper | What it has | What this adds |
| --- | --- | --- |
| [Oppenheim and Sajjad, 2605.05375v2](https://arxiv.org/abs/2605.05375) | Spin-2 noise of one local kernel is positive only for timelike and null momentum. They also say "re-coherence is favored" in the vector sector, and that dropping spacelike modes from the action implies "infinite diffusion" there. Repairs left to "future work". | All invariant kernels, with memory. The link from no decoherence to no response. Growing noise and an initial surface don't help. |
| [Oppenheim and Weller-Davies, 2302.07283v3](https://arxiv.org/abs/2302.07283) | The trace-only theory works, and recovering the rest of Einstein's equations is "the challenge". | A reason why the trace is the only option. |
| [Grudka and others, 2402.17844v3](https://arxiv.org/abs/2402.17844) | Section V calls the spin-2 correlation "overall ... positive and semi-definite". | True for timelike momentum, not for spacelike. |
| [Hirotani and Matsumura, 2603.29230v2](https://arxiv.org/abs/2603.29230) | Two covariant spin-2 models, eqs (32) to (34) and (38) to (39). | The first isn't positive at spacelike momentum. The second has no noise there, so it can't meet the trade-off for a static field. |
| [Carney and Matsumura, 2412.04839v1](https://arxiv.org/abs/2412.04839) | A scalar mediator with constant kernels. | Scalar kernels that depend on momentum. |
| [Gundhi, Diosi and Carlesso, 2507.06954v2](https://arxiv.org/abs/2507.06954) | Invariant scalar noise with memory and finite heating, but no force. | A force and the trade-off added. |
| [Diosi, 2404.07723v2](https://arxiv.org/abs/2404.07723) | Memoryless hybrid noise diverges in relativity. | Memory doesn't rescue spin-2. |

**In fairness.** Oppenheim and Sajjad say plainly that the vector sector is unresolved and that either repair looks problematic. Grudka and co-authors warn that their theory "may no longer be covariant". Hirotani and Matsumura say they "do not verify" the trade-off for their non-local kernels. The indefinite sign was already known. The general no-go is what we haven't found elsewhere.

**What would change our mind.** A positive, boost-invariant decoherence kernel that gives a non-zero rate for the spinning ring, or an earlier paper with the same theorem.

Data quoted from [Will's review, 1403.7377](https://arxiv.org/abs/1403.7377) and [Gravity Probe B, 1105.3456](https://arxiv.org/abs/1105.3456). Both were opened.

## Files

- [PROOF.md](PROOF.md): the proofs.
- [LOG.md](LOG.md): what happened, in order.
- [DEAD-ENDS.md](DEAD-ENDS.md): what didn't work.
- `scripts/verify.py`: the checks.
