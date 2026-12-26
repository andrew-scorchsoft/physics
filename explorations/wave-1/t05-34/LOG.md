# Log for T05-34

All entries are dated 2026-12-26, in the order they happened.

## 1. Reading

Searched under: covariant classical-quantum gravity, hybrid dynamics, postquantum gravity, Lorentz-invariant noise kernel, spin-2 noise covariance at spacelike momentum, relativistic collapse with a stress-tensor or trace operator, classical electromagnetism with quantum charges, Lorentz-invariant random tensor fields.

Papers opened, and what matters here:

- Oppenheim and Weller-Davies 2302.07283v3. The covariant path integral. They note that only the trace choice of the noise tensor is positive outright, and that the general one isn't.
- Grudka, Morris, Oppenheim, Russo and Sajjad 2402.17844v3. Section V calls the spin-2 correlation kernel "overall ... positive and semi-definite".
- Oppenheim and Sajjad 2605.05375v2 (September 2026). **The closest work.** Section III shows that the spin-2 noise of their local kernel is positive only for timelike and null momentum. The subsection "The Vector Sector" says "re-coherence is favored" there. Appendix C offers two repairs, a preferred frame or a kernel "restrict[ed] ... to time-like p", and leaves a "detailed investigation to future work".
- Hirotani and Matsumura 2603.29230v2. Two more covariant spin-2 noise models, eqs (32) to (34) and (38) to (39).
- Carney and Matsumura 2412.04839v1. A scalar mediator with constant kernels. "We make no claims" about other kernels.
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

For the least noise allowed, with Newton's law modified below a length L by Example A's f (n = 12), a nucleon gas heats at about 3e-33 W/kg for L = 50 micrometres and 3e-10 W/kg for L = 1 picometre. NUMERICAL, non-relativistic, nucleons treated as independent. So heating data don't kill the scalar version by themselves. Light bending does.

## 8. State at the end

Theorem A: PROVED on paper, algebra checked by machine in two ways. Best next step: a hostile referee on section 3 of PROOF.md, then the minimum amount of Lorentz violation needed to get frame dragging back.
