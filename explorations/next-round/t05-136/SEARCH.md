# T05-136: has anyone already done this?

*Search done on 26 December 2026 by one AI agent. No specialist has checked it. Lines marked "our reading" are ours alone.*

**The question.** Suppose gravity is linear, causal and exactly relativistic, chances are linear in the quantum state, and empty space gives out finite energy. Must Newton's pull then be able to entangle slow masses?

## Verdict

**We found nobody who states the whole claim. But it's three published steps put together, so it's a short corollary.**

| Step | Who has it | Status |
|---|---|---|
| 1. A pull that can't entangle must come with a minimum noise on slow masses | [Kafri and Taylor, 1311.4558](https://arxiv.org/abs/1311.4558); general form in [2603.26075](https://arxiv.org/abs/2603.26075) | KNOWN |
| 2. If the law and the vacuum look the same to everyone, the glow is zero or infinite | [Pearle, quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046), section I; [Myrvold, 1709.03219](https://arxiv.org/abs/1709.03219), section on the need for a stable vacuum | KNOWN |
| 3a. Noise at timelike momentum makes pairs at first order | Pearle, section IV | KNOWN |
| 3b. Noise at spacelike momentum jostles slow matter, spares empty space at first order, but makes pairs at second order | Pearle, sections V to VII and figure 5 | KNOWN for one coupling |

Step 3b is the "glow at second order" that sparked this idea. It was published in 1999.

## The papers that matter most (all opened)

**1. Pearle, "Relativistic Collapse Model With Tachyonic Features", [quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046).**
- *Has:* our toy model. A random field with a spacelike spectrum couples to the square of a matter field. He says first-order production vanishes, and that "there is pair production out of the vacuum in order γ²". He blames the propagator between the two kicks.
- *Has:* a way out too. Remove the time-ordering and the vacuum is quiet at every order. The price is that particles can leave their light cones.
- *Lacks:* gravity, entanglement, and a proof for other couplings.
- His [2005 paper](https://arxiv.org/abs/quant-ph/0502069) lists five things nobody had managed at once: relativity, locality, no memory, a quiet vacuum, and agreement with experiment.

**2. Myrvold, [1709.03219](https://arxiv.org/abs/1709.03219).** With no memory, standard matter fields and causality, a stable vacuum forces evolution with no randomness. Put with step 1, this gives the claim at once for theories **without memory** (our reading). It doesn't cover memory.

**3. Caponi, [Zenodo 25095780](https://zenodo.org/records/25095780), version 7.9, 11 December 2026.** Not peer reviewed. The closest in aim. Open question 4 argues that "the tachyonic road is closed when the record sources gravity", with memory allowed, and that "If this is right, the glow is forced in record-sourced models". It covers records only, uses a different argument, and doesn't mention entanglement between masses. We searched its text for the word.

**4. Oppenheim and Sajjad, [2605.05375](https://arxiv.org/abs/2605.05375).** Classical gravity with covariant noise. They find that the spin-2 part of the noise is "positive semi-definite" only for "timelike and null Fourier modes". They name two repairs, in the appendix "Non-PSD Modes": a preferred frame, or timelike noise only. They argue the bad part isn't a true degree of freedom, but admit that with matter "the evolution would no longer be positive". This is one family of kernels. They don't discuss entanglement.

**5. Oppenheim, Russo and Weller-Davies, [2401.05514](https://arxiv.org/abs/2401.05514).** Says that a positive noise matrix that captures "the transverse part of the Einstein equations is not possible in Lorentzian signature". Only the trace works. Their trace-only theory doesn't bend light. [2302.07283](https://arxiv.org/abs/2302.07283) makes the same choice of the trace, and calls the rest "the challenge".

**6. Fabiano, Fujita, Matsumura and Carney, [2603.26075](https://arxiv.org/abs/2603.26075).** The minimum noise for slow masses. It assumes evolution local in time and Galilean symmetry. No relativity, no vacuum.

**7. Carney and Matsumura, [2412.04839](https://arxiv.org/abs/2412.04839).** A classical scalar field coupled to quantum matter. Scattering looks relativistic at lowest order. The theory "does not have a stable ground state". They ask whether any classical system can be coupled in a relativistic way. No theorem.

**8. Miki and others, [2611.17642](https://arxiv.org/abs/2611.17642).** Linear classical gravity with memory and any input state. It separates the no-entanglement limit from the vacuum-fluctuation limit. We searched it for "Lorentz" and found no assumption that the noise looks the same to every observer.

**9. No-memory equations.** [Diósi, 2206.05701](https://arxiv.org/abs/2206.05701), finds a flaw in Poulin's unpublished Lorentz-invariant equation and says such equations "should not exist". A [Caltech thesis by Wang](https://thesis.caltech.edu/16112/) follows the Preskill-Poulin project and reports that three approaches fail (introduction read, rest by word search). [2312.04069](https://arxiv.org/abs/2312.04069) (abstract and word search) builds a consistent one for a particle that fades away, but with no force between particles.

**10. Relativistic entanglement tests.** [2409.01364](https://arxiv.org/abs/2409.01364) proposes entangling two spinning balls by frame dragging. It notes that the Diósi-Penrose model doesn't touch spin directions, so it doesn't spoil the test. [2209.09273](https://arxiv.org/abs/2209.09273) proposes entangling light with a mass. Neither asks what noise relativity allows.

## What isn't covered by these

- One statement that joins the steps and says what a null bench test would mean.
- Step 3b for any coupling. We give an argument in [ATTACK.md](ATTACK.md).
- A stronger point that came out of the attack: relativity alone, with no condition on the glow, stops noise from hiding links that involve light or spin. **We found no earlier example** of that statement. Papers 4 and 5 hold most of the ingredients, so it could fairly be called a corollary.

## Who would call the original claim folklore

Collapse-model experts would point to Pearle and Myrvold. People who build classical gravity already accept heating or a preferred frame. This is our guess. We haven't asked anyone.

## What we searched (26 December 2026)

- **Web**, 8 searches: relativistic no-go for classical gravity and entanglement; Poulin and Preskill; spacelike noise and vacuum production; positive covariant noise and the trace; the same through the little group; Unruh-Wald and Banks-Susskind-Peskin; Bedingham and Pearle 2025; null result and relativity.
- **arXiv**, about 40 abstract searches: Lorentz invariant with Lindblad, diffusion and noise kernel; classical-quantum with Lorentz; swerves; tachyonic noise; frame dragging, light and spin-2 with entanglement; papers from mid-November to 26 December 2026 on classical gravity, noise and collapse. Its phrase matching is crude.
- **Papers citing the closest ones**, titles read on INSPIRE: Pearle 1999 (44), Myrvold (19), 2206.05701 (19), 2404.07723 (14), 2412.04839 (11), 2603.26075 (10), 2507.06954 (4), 2611.17642 (3), 2605.05375 (2), 2512.19346 (1).
- **Zenodo**, 6 searches, and the Caponi note. Also skimmed: [25252692](https://zenodo.org/records/25252692) and [25555074](https://zenodo.org/records/25555074) (description only). Neither is relativistic.
- **GitHub**, 4 searches. Nothing relevant.
- Earlier searches in [quiet-vacuum](../../quiet-vacuum/PRIOR-WORK.md) and [half-quantum](../../half-quantum/PRIOR-WORK.md) were read first and not repeated.

**Not opened.** Banks, Susskind and Peskin 1984. Unruh and Wald 1995 (the file wouldn't download). Alicki, Fannes and Verbeure. Poulin's 2017 talk. Kafri, Taylor and Milburn 2014. Bedingham and Pearle 2025. Books. "Not found" means not found in this search.

**A caution about words.** Some "classical" models can entangle if their noise is non-local ([2612.39828](https://arxiv.org/abs/2612.39828), abstract, 23 December 2026). So say "a pull that never entangles", not "classical gravity".
