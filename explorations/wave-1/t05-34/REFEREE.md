# Referee report on T05-34

26 December 2026. AI referee, not the author. No specialist has read either document.

## Verdict

**Holds, with fixes.** I tried to break Theorem A, Corollary A1 and the scalar counterexamples, and none of them broke. The registry claim is false as written. Four things need changing before this is quoted elsewhere:

1. The headline leaves out a hypothesis: **the decoherence must be finite**, not just the metric noise.
2. The closest earlier statement was missed. A January 2024 paper by Oppenheim, Russo and Weller-Davies already says, without proof, that the local version is impossible.
3. One sentence about Oppenheim and Sajjad says more than they do.
4. Neither scalar example does everything at once, and the README should say so.

## What I did before reading the proof

I wrote my own argument and code first (`scripts/referee/before_reading.py`). It works in the full 4x4 tensor space and solves for every invariant form at fixed momentum, without assuming the spin projectors.

| Momentum | Invariant forms on conserved sources | Positive ones |
| --- | --- | --- |
| Spacelike | 2 symmetric, 0 antisymmetric | only the trace |
| Timelike | 2 symmetric, 0 antisymmetric | a whole wedge, spin-2 included |
| Null | 2 symmetric, 1 antisymmetric (left- against right-handed waves) | a whole wedge |

My route to the theorem was the same as the author's: positivity kills spin-2 decoherence at spacelike momentum, the trade-off then kills the response there, and causality kills it everywhere.

## Attempts to break it

| Attack | Result |
| --- | --- |
| An odd-looking invariant form, such as a handed one | None at spacelike momentum. A handed term exists at null momentum, but Theorem A never uses null momentum. |
| The bad sources aren't physical | They are. Two mass layouts give +2/3 and two spin states give -2, for the same form. |
| Non-Gaussian noise | The inequality in section 1 is right. I rederived it and tried 4,000 random pairs. The largest ratio was 0.92 of the bound. |
| An initial surface and growing noise | Step 5 is sound. The superpotential has the right symmetries and rebuilds the source. |
| Noise that breaks Lorentz symmetry | No help. Zero decoherence already forces zero response. |
| Causality of G isn't causality of F2 | A real gap in the wording, but it can be closed. See fix 5. |
| **Infinite decoherence** | **Gets round the headline as worded.** See fix 1. |
| The exact 1/r pole at the light cone | Not allowed for a steady field. I found this myself first. The author has it as B3. |
| Example B isn't really Newton | It is 1/r inside a window only. See fix 4. |

I read `verify.py` line by line and ran it. All 21 checks pass in under five seconds, and they test what they say they test. My own integration gives the same ring exponent, -24.230. I also checked by hand the heating formula, B1, B3, B4(ii) to (iv), and the branch signs in Example B.

## Required fixes

### 1. Say that decoherence must be finite

Theorem A assumes D is a continuous quadratic form, so finiteness is there in PROOF.md. The headline and the README leave it out, and the README's list of escapes doesn't mention infinite decoherence. It is a real escape on paper. Let D be infinite for any source with a non-zero traceless part. That rule is positive and boost invariant, and it allows any response with no noise at all. Oppenheim and Sajjad name this option in section II: letting the Weyl part evolve deterministically "leads, for example, to an infinite decoherence rate for tensorial matter".

**The escape can probably be closed by observation, which would make the result stronger.** At fixed spacelike p, the sources with finite D form a subspace that boosts preserve. The spin-2 part is irreducible, so D there is either zero or infinite, with nothing in between. Any two different mass layouts differ in their spin-2 part. If D is infinite, every spatial superposition dies at once, and matter-wave interference shows that it doesn't. So the choice becomes: no spin-2 response, or infinite noise, or no interference. This is a **sketch at fixed momentum**, not a proof on the full space of sources.

### 2. Cite the paper that already states the local version

[Oppenheim, Russo and Weller-Davies, 2401.05514](https://arxiv.org/abs/2401.05514), just before their eq (19): "Unfortunately, choosing a positive semi-definite D0, and capturing the transverse part of the Einstein equations is not possible in Lorentzian signature." They then keep only the trace. The same paper builds a classical-quantum version of Nordström's scalar gravity and says Nordström gravity "does not predict the bending of light".

- **Already published:** the local no-go as a statement, its cause (the signature), the trace-only fallback, and that fallback's failure on light bending.
- **Not in that paper:** a proof, kernels with memory, invariance under boosts as the assumption, any link from decoherence to response, or timelike momentum.

The README's table says this work adds "a reason why the trace is the only option". That needs softening.

Also quote [Oppenheim and Weller-Davies, 2302.07283v3](https://arxiv.org/abs/2302.07283), around eq (27). They propose positive kernels D0(x, x') with memory and say such a theory "may have an advantage in terms of suppressing heating and diffusion". That partly anticipates why the registry claim fails. It is also the class that Theorem A closes for spin 2, so it makes the theorem more useful.

### 3. Correct the reading of Oppenheim and Sajjad

The README says they "say plainly ... that either repair looks problematic", meaning a preferred frame or timelike-only kernels. Their sentence is about something narrower: "This would be done by either fixing Vi for those modes, or setting it free: either choice appears to be problematic for non-relativistic qi." The two choices are two ways of *excluding spacelike modes*. They don't call the preferred frame problematic. They say current tests "need not be sensitive" to it.

This has two consequences:

- They already suspected that the timelike-only repair fails for slow matter. Credit them for that.
- "Theorem A closes the second" is true only when noise and decoherence are both finite. "Setting it free" means infinite noise and "fixing" means infinite decoherence, which are the two cases the theorem leaves out.

### 4. Say what each scalar example doesn't do

- **Example A** has an exact long-range 1/r force, but its noise isn't steady, so it has to start on some initial surface. The kernels are Lorentz invariant. The state of the field isn't.
- **Example B** is invariant in every respect, but it is 1/r only between two lengths. With b = 1e-8, V(r) x 4 pi r is 0.999 at r = 20, 0.88 at r = 2,000 and 0.03 at r = 200,000.

By B1 and B3 no example can do everything. The registry claim still dies, because it asks only for "Newton's attraction between slow masses", and Example B gives that over any range you like. But "with no preferred frame" should be tied to Example B.

### 5. Small repairs to PROOF.md

- **A1, causality.** The physical assumption is that G vanishes outside the forward cone. The proof assumes it of F2. Here is a repair. The operator p^4 Pi_2 is a polynomial in p, so it turns compact sources into compact, conserved, traceless ones. The response to those is causal and vanishes at spacelike p, so it vanishes everywhere. This needs no Lorentz invariance of the response, so there is a stronger corollary for free: **if decoherence is invariant and both D and M are finite, no source built this way has any causal response, at any momentum.** Invariance of the response is still needed to say that light isn't bent.
- **Step 5** uses continuity of G without assuming it. That's fine, because Lemma 1 with D continuous implies it. Say so.
- **Step 2** produces a complex Hermitian matrix, while Lemma 2 is stated for real forms. Apply Lemma 2 to the real part, then use Cauchy-Schwarz.
- **"Only spin-0 can be classical"** is proved for conserved vectors and conserved two-index tensors. Lemma 2 covers other finite tensors, but the README should say that step in words.

### 6. LOG.md

- Section 7 gives heating numbers marked NUMERICAL with no script. I recomputed them: 2.6e-33 W/kg at 50 micrometres and 3.2e-10 W/kg at 1 picometre. The log's figures are right to one digit. `after_reading.py` now covers them.
- Carney and Matsumura's "We make no claims" is about decoherence and diffusion functions that are "field-dependent functionals", not about every other kernel. Reword.

## Checks on the other quotations

I opened the versions cited.

- **Exact:** the Oppenheim and Sajjad quotes on spin-2 positivity, "re-coherence is favored", "infinite diffusion" and "time-like p"; Grudka and others' "overall ... positive and semi-definite" and "may no longer be covariant"; Hirotani and Matsumura's equations and "do not verify"; Oppenheim and Weller-Davies' "the challenge"; the Cassini and Gravity Probe B numbers.
- **In fairness to Grudka and others:** they say in the same paper that their tensor "is not positive semi-definite" and call the negative directions "benign". The table should add that.

## Other earlier work I looked for

Searches on arXiv and the web, up to 26 December 2026. Terms included classical gravity with decoherence or noise since May 2026, Lorentz-invariant noise and collapse, noise kernels, tachyons and infinite-component fields, random tensor fields, covariant hybrid electrodynamics, and swerves from causal sets. No paper with the full theorem turned up. That doesn't prove there isn't one.

- **The mathematics is standard.** Non-compact groups like SO(2,1) have no non-trivial finite-dimensional unitary representations. That is why finite-component tachyons have no spin. Lemma 2 is an elementary form of this and shouldn't be sold as new. The use made of it is what may be new. I didn't manage to open a textbook page to cite for this.
- [Pietsch and others, 2605.12172](https://arxiv.org/abs/2605.12172) (May 2026) treat mass currents in a hybrid collapse model. Their positivity condition uses "the 4 x 4 identity matrix", which picks a frame. That fits Theorem A and is worth citing.
- [Freidel and Oberfrank, 2601.17849](https://arxiv.org/abs/2601.17849) study Lorentz-invariant noise from quantum states. A text search found no spacelike no-go.
- [Gundhi and others, 2507.06954](https://arxiv.org/abs/2507.06954) say that a scalar collapse operator "ensures the Lorentz covariance" and suggest the trace of the stress tensor. They don't argue that other operators fail.
- Text searches of 2611.17642, 2611.21546, 2611.38148 and 2612.39828 found nothing on this theorem.

## What would change my verdict

- A finite, positive, boost-invariant decoherence form that is non-zero on a mass current at spacelike momentum.
- An earlier paper with the memory-kernel version, which would make this KNOWN.

## In fairness

The author replaced a false target with a better one, wrote the kill tests first, planted failures and listed limits honestly. The proof is short enough for a specialist to check in an hour, and one should.

## Scripts

Run them from this folder. Both finish in a few seconds.

- `python scripts/referee/before_reading.py`
- `python scripts/referee/after_reading.py`. Its first run failed because I had swapped the wrong pair of indices. The author's formula was right.
