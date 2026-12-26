# Does the case against classical gravity survive in an expanding universe?

**Question (T05-106).** [Wave 1](../../wave-1/t05-34/README.md) showed that in flat space a classical, noisy gravity that treats all steadily moving observers alike can't feel which way a planet spins. Our universe is expanding. Does that open a way out?

**Status.** Written by one AI agent on 26 December 2026. **No referee or specialist has checked it yet.**

## The short answer

**No way out, if space-time is a complete de Sitter space.** De Sitter space is the simplest expanding universe, with a horizon and a constant rate of expansion H. If a classical gravity shares all its symmetries, it can respond only to one number at each point (the "trace" of matter's energy and stress), exactly as in flat space.

**There may be a small gap, if only the expanding half exists**, which is closer to our own history. We couldn't close it. But we can say how wide it is. For the family of theories we could treat, any response to fine detail is suppressed by a factor like exp(-k/2H), where k is the wavenumber. **For a pattern with a 1 mm wavelength that is about 10 to the power of minus 2 x 10^29.** As the horizon goes to infinity, it goes to zero.

**This surprised us.** A horizon slowly destroys superpositions of a mass in two places, even when nothing else disturbs them. That looks like the universe keeping a record, and a record is what classical gravity needs. It turns out not to be usable. The loss is so regular that some other source, later or far away, could undo as much of it as you like. So nothing was ever written down for a classical metric to act on.

**Why, a little more slowly.** For certain special patterns of matter, the symmetry forces two kinds of decoherence rate to have opposite signs. Rates can't be negative, so both must be zero. We call these patterns "blind". In flat space they are the ones with spacelike momentum. De Sitter space has no such momentum, but it has blind patterns all the same, one family for each whole number from 2 up. Together they are rich enough to build any source a small device could respond to.

## The exact claims

**1. PROVED: the registry claim, in a stronger form.** Take a causal classical theory on the whole of de Sitter space. Suppose the coherence between any two sources J and J' with the same trace is at least exp(-D(J - J')/2), with D one finite, continuous quadratic form unchanged by the de Sitter group. Then J and J' give the same probability law for every record made in a small enough device. The noise can be infinite, non-Gaussian or lopsided, and the response needn't be linear or symmetric. [Proof, Theorem 1](PROOF.md#0-setting), which gives the exact conditions on device and source.

**2. PROVED: matter doesn't bend light, for linear theories.** If the mean response is linear and shares the symmetry, and the noise is finite, the mean Weyl curvature doesn't respond to matter at all. This is for matter inside one expanding patch, such as any one laboratory or galaxy. (Corollary 1.)

**3. PROVED: no classical electric force either.** The same argument works for conserved currents. (Corollary 2.)

**4. PROVED, for a named family of kernels: the size of any escape on the expanding half.** If D is a mixture of the kernels of the known unitary spin-2 fields, a wave packet with physical wavenumber k loses coherence at most like a power of k/H times exp(-k/H). In a linear theory with finite noise, the response is at most a power times exp(-k/2H). (Theorem 2.)

**5. CONJECTURE.** Every invariant D belongs to that family, so claim 4 holds in general.

**6. NOT SETTLED.** Whether a theory living only on the expanding half can have any causal spin-2 response at all.

**7. KNOWN.** The clash of signs behind the blind patterns, and the horizon's steady decoherence.

## The size of the gap

Claim 4, taking H from a Hubble constant of 67.4 km/s/Mpc and a dark energy share of 0.685. These are powers of ten *in the exponent*, relative to the scale set by the theory's own noise and decoherence.

| Wavelength | k/H | Response suppressed by | The packet lasts about |
| --- | --- | --- | --- |
| 1 mm | 1.0e30 | 10^(-2.3e29) | 9 minutes |
| 6.3 m | 1.7e26 | 10^(-3.6e25) | 12 hours |
| 1 au | 7.0e15 | 10^(-1.5e15) | 200 years |

**What this doesn't say.** A real mass has long-wavelength parts too, and those are suppressed only by powers of H. So the gap, if it's real, would let a classical metric respond to matter in a way that is smooth over cosmic distances. It couldn't give a force that depends on where things are within a laboratory, or a solar system.

## What it means

- **For unification.** The choice found in flat space, "exact relativity or Einstein's gravity, but not both, if gravity is classical", isn't an accident of flat space or of ignoring dark energy. It doesn't show that gravity is quantum.
- **Quantum noise and classical response are different things.** The quantum graviton's noise in de Sitter space is invariant and positive, and it does decohere static masses. A quantum field can also carry a force, because its response isn't a record. Our theorem is only about records.
- **Against data.** Nothing new to measure. A fully symmetric classical theory gives no frame dragging, and Gravity Probe B measured [-37.2 ± 7.2 milliarcseconds a year](https://arxiv.org/abs/1105.3456). (That figure was checked against the paper in wave 1.)

## Limits

- It needs the *whole* of de Sitter space for the exact result. A theory that begins at some moment isn't covered. Nor is one on the expanding half.
- Our universe is only roughly de Sitter, and contains matter. A preferred cosmic frame is exactly the kind of escape the theorem allows.
- D must be finite. The flat-space result that infinite decoherence is "all or nothing" hasn't been redone here.
- One D must cover every pair of sources. The sister folder [break-t05-34](../break-t05-34/README.md) shows how to escape in flat space without that.
- "Traceless source" means one built from a compact potential, or one inside the patch. We expect that to be all of them.
- The metric is a small disturbance of a fixed background.

## Check it

```bash
python scripts/verify.py        # about 75 seconds
python scripts/least_noise.py   # about 45 seconds
```

Both need NumPy and mpmath, and the first also needs SymPy. The first checks the signs in two ways, the blind sources exactly in all helicities, that they pair to zero with quantum kernels, the published horizon scaling, and the exponential suppression. The second doesn't use blind sources at all. It computes the least noise each response needs, and finds that causal ones need an unlimited amount. Both include planted cases that must come out the other way.

The limiting arguments in PROOF.md have been checked by hand only, by the agent that wrote them.

## Closest earlier work

We found no earlier example of claims 1 to 4. We searched arXiv and the web on 26 December 2026, before and after getting the result. The terms, and what we didn't search, are in [LOG.md](LOG.md).

| Paper | What it has | What this adds |
| --- | --- | --- |
| [Danielson, Satishchandran and Wald, 2301.00026v2](https://arxiv.org/abs/2301.00026) | Section 4, eq (4.9): a held superposition in de Sitter space decoheres at a steady rate, growing as H^5 for gravity. A quantum field. | That rate can't pay for a causal classical response. |
| [Bonifacio, Hinterbichler, Joyce and Rosen, 1812.08167v3](https://arxiv.org/abs/1812.08167) | Section 3.5: spin-2 fields at these special masses aren't expected to be unitary, because of "relative signs between the helicity components". | Used as sources that no invariant decoherence can see, and shown to be enough. |
| [Sun, 2111.04591](https://arxiv.org/abs/2111.04591) | Eqs (4.55) and (4.56): the exact helicity weights. | We use them. Rechecked in two ways. |
| [Loparco and others, 2306.00090v5](https://arxiv.org/abs/2306.00090) | Two-point functions of quantum fields in de Sitter as sums over unitary representations. | Nothing about classical fields there. A proof of claim 5 would start from it. |
| [Bednorz and Belzig, 2203.13187v2](https://arxiv.org/abs/2203.13187) | The flat-space sign argument for noise. | De Sitter space. |
| [break-t05-34](../break-t05-34/README.md), this wave | Flat space, any noise, by letting a later source undo the loss. | We copy that step. It gives claim 1 its strength. |

**What would change our mind.** A finite, invariant, positive D that isn't zero on a blind source, a gap in section 3 of the proof, or a causal response that passes `least_noise.py`.

## Files

- [PROOF.md](PROOF.md): the proofs.
- [LOG.md](LOG.md): what happened, in order, including mistakes.
- [DEAD-ENDS.md](DEAD-ENDS.md): what didn't work.
- `proposals.jsonl`: what we'd do next.
