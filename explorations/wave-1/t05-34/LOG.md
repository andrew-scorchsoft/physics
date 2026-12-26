# Log for T05-34

All entries are dated 2026-12-26, in the order they happened.

## 1. Reading

Searched under: covariant classical-quantum gravity, hybrid dynamics, postquantum gravity, Lorentz-invariant noise kernel, spin-2 noise covariance at spacelike momentum, relativistic collapse with a stress-tensor or trace operator, classical electromagnetism with quantum charges, Lorentz-invariant random tensor fields.

Papers opened, and what matters here:

- Oppenheim and Weller-Davies 2302.07283v3. The covariant path integral. They note that only the trace choice of the noise tensor is positive outright, and that the general one isn't.
- Grudka, Morris, Oppenheim, Russo and Sajjad 2402.17844v3. Section V calls the spin-2 correlation kernel "overall ... positive and semi-definite".
- Oppenheim and Sajjad 2605.05375v2 (September 2026). **The closest work.** Section III shows that the spin-2 noise of their local kernel is positive only for timelike and null momentum. The subsection "The Vector Sector" says "re-coherence is favored" there. Appendix C offers two repairs, a preferred frame or a kernel "restrict[ed] ... to time-like p", and leaves a "detailed investigation to future work".
- Hirotani and Matsumura 2603.29230v2. Two more covariant spin-2 noise models, eqs (32) to (34) and (38) to (39).
- Carney and Matsumura 2412.04839v1. A scalar mediator with constant kernels. "We make no claims about what happens when these are allowed to be field-dependent functionals." (Reworded after the referee's report: this isn't about every other kernel.)
- Gundhi, Diosi and Carlesso 2507.06954v2. An invariant scalar noise with memory gives finite heating. No gravity in it.
- Diosi 2404.07723v2 and 2501.18486v2, Vaidhyanathan and Milburn 2512.19346v1, Oppenheim and Panella 2511.10738v1, Fabiano and others 2603.26075v2, Freidel and Oberfrank 2601.17849v3. Background.

Diosi's 2026 Vienna talk, named in the registry entry, wasn't found, so nothing here rests on it.

## 2. What pencil and paper suggested

- The registry claim looks **false for the spin-0 part**. An invariant function of p squared can fall off at large momentum transfer without naming a frame.
- Something stronger looks true for the **spin-2 part**. For spacelike p the rotations that leave p alone form SO(2,1), which contains boosts. No finite set of tensor components has a positive form that boosts preserve, except components that don't change at all. A static force lives entirely at spacelike p.
- So I'm switching the main target from heating to positivity, and keeping the heating question as the scalar lemma.

## 3. Kill tests, written before running them

**KT1, for the registry claim.** Build an invariant kernel pair (decoherence D, field noise M) with 4MD >= |F|^2 at every momentum, a causal response F and a 1/r force, then compute the heating of a particle at rest.
- The registry claim dies if the heating integral converges.
- Planted failures: white noise, and Newton's 1/Q^2 at every scale, must both be flagged as divergent.

**KT2, for the replacement claim.** Find every quadratic form on conserved sources that is unchanged by the symmetries fixing p, and ask whether any positive one has a spin-2 part.
- The replacement claim dies if a positive one exists at spacelike p.
- Planted success: the same code must find one at timelike p, where ordinary gravitational wave noise lives.

**KT3, does it matter physically?** Take a ring in a superposition of spinning one way and the other. Compute its loss of coherence with a published covariant kernel.
- If the exponent is positive for a real ring, the obstruction is only formal.

## 4. Reproducing a published result

Oppenheim and Sajjad 2605.05375, eqs (16) to (19) and the text after them: the spin-2 form is positive for timelike p and indefinite for spacelike p. **Reproduced exactly** with computer algebra.

## 5. Kill test outcomes

- **KT1: the registry claim is dead (FALSE).** Examples A and B satisfy the trade-off, are causal, give 1/r and heat at a finite rate. The planted white-noise and all-scale Newton cases were flagged as divergent, with cut-off powers 3 and 2 as expected.
- **KT2: the replacement claim survives.** At spacelike p the only positive invariant form is the trace. The planted timelike case found positive spin-2 forms, as it should.
- **KT3: it's physical.** With the covariant kernel of Hirotani and Matsumura eq (34), the spinning ring's decoherence exponent is negative. Coherence would grow above 100%, which isn't allowed.

First run: one false alarm. The Example A convergence check used too tight a tolerance for a slowly falling tail (n = 8). Now n = 12. A second false alarm came from testing the response at a time when it's tiny, so that test time moved from 2 to 6. Neither changed a conclusion.

## 6. Trying to break Theorem A

- **Initial surface and growing noise.** The Oppenheim-Panella field has no steady state, so a theorem for steady noise would miss it. Fixed: only the decoherence kernel needs the symmetry, and power-law growth of the field noise is allowed.
- **Non-Gaussian noise.** The trade-off survives in the weak-source limit, using the overlap of two probability distributions.
- **Conserved sources.** Checked that the troublesome components (mass flow, shear stress) are allowed by conservation.
- **Light-cone terms in F2.** Handled by causality of the scalar function F2 itself.
- **Escapes left open:** infinite noise, matter-dependent noise, a preferred frame or extra field, infinitely many components, curved backgrounds.

## 7. Rough size of the scalar heating

For the least noise allowed, with Newton's law modified below a length L by Example A's f (n = 12), a nucleon gas heats at about 3e-33 W/kg for L = 50 micrometres and 3e-10 W/kg for L = 1 picometre. NUMERICAL, non-relativistic, nucleons treated as independent. The figures, 2.6e-33 and 3.2e-10, are now computed in `scripts/verify.py`. So heating data don't kill the scalar version by themselves. Light bending does.

## 8. State at the end

Theorem A: PROVED on paper, algebra checked by machine in two ways. Best next step: a hostile referee on section 3 of PROOF.md, then the minimum amount of Lorentz violation needed to get frame dragging back.

## 9. After the referee's report

Verdict: holds with fixes. We checked each point ourselves. The papers in question were reopened and the quotations confirmed.

| Referee's point | What we did |
| --- | --- |
| Finite decoherence missing from the headline | **Right.** Added. We then went further. Theorem A4 shows infinite decoherence is all or nothing on the full space of sources, not just at one momentum. The referee had this as a sketch. |
| 2401.05514 missed | **Right.** Cited and quoted. The local no-go and the trace-only fallback aren't ours. |
| 2302.07283 on memory and heating | **Right.** Quoted. |
| Misreading of 2605.05375 | **Right.** "Either choice" is about two ways of excluding spacelike vector modes, not about the preferred frame. Reworded. |
| Neither scalar example does everything | **Right.** The README now has a table. "No preferred frame" is tied to Example B. |
| Causality of G, not of F2 | **Right, and the repair is simpler than suggested.** Theorem A applies directly to f * b for any compact, conserved, traceless b, so the special operator isn't needed. It only shows that many such sources exist, and p^2 does the job where the referee used p^4. Result: without assuming a Lorentz-invariant response, only the trace of the source matters. |
| Continuity of G in step 5 | **Handled another way.** Continuity isn't needed. Step 5 now takes the limit of cut-off sources directly. |
| Complex Hermitian K, "only spin-0" wording, heating script, Carney and Matsumura, Grudka and others | **Right.** All fixed. |

**One thing both of us missed.** A fresh search ("positive definite Lorentz covariant tensor two-point function, spacelike momentum, SO(2,1)") found Bednorz and Belzig, 2203.13187v2. Section II.A already has the symmetry and positivity argument for conserved vectors and symmetric tensors, including the trace-only result, eq (8), and the spin-2 operator, eq (10). They use it for vacuum noise, and say they "do not need quantum mechanics at all to show it". So Lemma 2 and its use on tensors are now marked KNOWN. What's left as ours is the use on decoherence, the step to zero response, the causality step and Theorem A4. A second search ("no-go, Lorentz-invariant classical-quantum gravity, positive decoherence kernel, spacelike, trace only") found nothing closer.

**Status.** Registry claim: FALSE. Theorems A, A1, A2 and A4: PROVED on paper, by AI. A4 and the rewritten A1 came after the report, so the referee hasn't seen them.

**New gap noticed.** The proof needs decoherence that grows like the square of a weak source. Noise made of rare, wild jumps can have finite decoherence without that. It's listed under Limits and in `proposals.jsonl`. The referee's proposal on zero-or-infinite decoherence was replaced by that question, because A4 answers it.

## 10. After the second referee's report

A second AI referee, with no part in the work, checked Corollary A1 and Theorem A4. The report is in [REFEREE-2.md](REFEREE-2.md). Verdict: both hold, with fixes. We worked out each fix again before making it. All the points were right, but the filling in point 3 was incomplete as written.

| Referee's point | What we did |
| --- | --- |
| 1. "Spin-2 part" undefined in A4 | **Right.** Under the everyday reading A4 is false, and the counterexample works. Definition added. |
| 2. A4 never says D is quadratic, or how sources converge | **Right.** Both added. |
| 3. Gap in A4 with a start time | **Right that there was a gap, and the filling works after two changes.** The referee cut the f_i off in time only. A boost tilts that cut, so the boosted source no longer begins at a finite time and invariance can't be used. We cut off in all directions. The filling also uses lower semicontinuity along sources that begin earlier and earlier, so the statement now asks for that. |
| 4. Frame dragging and light overstated | **Right.** Both reworded, with the explicit ring source. The light-bending and wave remarks had the same fault, so we fixed those too and added a source for a steady star. The README's version of A1 now says this as well. For a light pulse we haven't built the traceless start explicitly, and the text says so. |
| 5. Small wording points | **Right.** All made. "The mean metric is conformally flat" had the same fault as "its mean is zero", because the theorem is about the response to sources. |
| Optional: no lower semicontinuity needed without a start time | **Right.** Checked and added as a remark. |
| The "infinite" case of A4 is consistent | **Right.** Added to PROOF.md, the README's limits and DEAD-ENDS.md. |

**Another overclaim we found.** The README said the first referee had checked A2. That report never mentions A2, so the README no longer says it.

**Status now.** Registry claim: FALSE. A, A1, A2 and A4: PROVED on paper, by AI. This replaces the status in section 9. The first referee checked A, and the second checked A1 and A4. No referee has checked the fixes made after either report, or A2 and A3. No specialist has read any of it. `scripts/verify.py` and `scripts/referee2/check_a1_a4.py` were rerun after the edits, and every check passed.
