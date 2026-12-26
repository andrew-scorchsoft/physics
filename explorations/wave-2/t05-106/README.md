# Does the case against classical gravity survive in an expanding universe?

**Question (T05-106).** [Wave 1](../../wave-1/t05-34/README.md) showed that in flat space a classical, noisy gravity that treats all steadily moving observers alike can't feel which way a planet spins. Our universe is expanding. Does that open a way out?

**Status.** Written by one AI agent on 26 December 2026. A second AI agent, with no part in the work, then read the proof line by line ([REFEREE.md](REFEREE.md)). It found that the main theorem holds, that claims 2 and 4 needed narrower wording, and that our headline about a "small gap" was wrong. We corrected all of that afterwards, and nobody has rechecked the new text. The example in claim 6 has since been checked by a fresh agent ([HALF-CHECK.md](HALF-CHECK.md)). **No specialist has read any of it.**

## The short answer

Some physicists ask if gravity could be an ordinary, non-quantum field with random noise in it. Such a field keeps a record of where matter is, and that slowly destroys *superpositions*, the quantum state of being in two places at once. The loss is called *decoherence*. We ask what such a gravity could feel if it treats every place, time and direction alike.

**No way out, if space-time is a complete de Sitter space.** De Sitter space is the simplest expanding universe, with a horizon and a constant rate of expansion H. If a classical gravity shares all its symmetries, and never destroys a superposition completely, it can respond only to one number at each point (the "trace" of matter's energy and stress), exactly as in flat space.

**If only the expanding half exists, there is a gap, but it's too small to help.** That half is closer to our own history, which had a beginning. The referee found an example there of a classical response that breaks our exact conclusion, and [a fresh agent checked it](HALF-CHECK.md). It works, but it picks out a place, so it doesn't treat everywhere alike. The same agent showed that for matter moving steadily and slower than light, such a response is still absurdly weak. For the Earth's frame dragging the factor is about 10 to the power of minus 5.7 x 10^18. That covers one named family of theories, and nobody has refereed it. It isn't a statement about our own universe, whose history is more complicated.

**We first said that this gap was fantastically small. That was FALSE as a general claim.** We'd found that a ripple in matter with a wavelength of 1 mm gets a response suppressed by about 10 to the power of minus 2 x 10^29. That's right for the one kind of ripple we tried, which fades in and out slowly, over about 9 minutes. A shorter-lived ripple isn't suppressed like that.

**What it doesn't mean.** It doesn't show that gravity is quantum, and it gives no new test.

**The main result surprised us.** A horizon slowly destroys superpositions of a mass in two places, even when nothing else disturbs them. That looks like the universe keeping a record, and a record is what classical gravity needs. It turns out not to be usable. The loss is so regular that some other source, later or far away, could undo as much of it as you like. So nothing was ever written down for a classical metric to act on.

**Why, a little more slowly.** For certain special patterns of matter, the symmetry forces two kinds of decoherence rate to have opposite signs. Rates can't be negative, so both must be zero. We call these patterns "blind". In flat space they are the ones with spacelike momentum. De Sitter space has no such momentum, but it has blind patterns all the same, one family for each whole number from 2 up. Together they are rich enough to build any source a small device could respond to.

## The exact claims

**1. PROVED: the registry claim, in a stronger form.** Take a causal classical theory on the whole of de Sitter space. Suppose the coherence between any two sources J and J' with the same trace is at least exp(-D(J - J')/2), with D one finite, continuous quadratic form unchanged by the de Sitter group. Suppose too that J - J' either lies inside the contracting patch around the device, or is built from a potential of limited extent. Then J and J' give the same probability law for every record made in a small enough device. The noise can be infinite, non-Gaussian or lopsided, and the response needn't be linear or symmetric. [Proof, Theorem 1](PROOF.md#0-setting), which gives the exact conditions on device and source.

**2. PROVED: matter doesn't bend light, for linear theories that share the symmetry.** This is also on the whole of de Sitter space. Suppose the mean response is linear, causal and unchanged by the de Sitter group. Suppose the noise is finite and obeys the usual trade-off with D, and that D is finite, continuous and unchanged by the group on *all* conserved sources, including those with a trace. Then the mean Weyl curvature doesn't respond to matter at all. This is for matter inside one expanding patch, such as any one laboratory or galaxy. (Corollary 1.)

*Without the shared symmetry this is* **FALSE.** The referee gave a simple counterexample, whose response picks out a family of cosmic observers. It depends only on the trace, so it doesn't touch claim 1. [Details](PROOF.md#4-corollaries)

**3. PROVED: no classical electric force either.** The same argument works for conserved currents, on the whole of de Sitter space, with the same kind of condition on the source. (Corollary 2.)

**4. PROVED, for a named family of kernels and one family of packets.** Work on the expanding half. Let D be a mixture of the kernels of the known unitary spin-2 fields, with weights that grow at most like a power of the mass. Take a transverse wave packet that is Gaussian in time, has physical wavenumber k at its centre, and has width sqrt(k/H) in phase. So it lasts about 1/sqrt(kH). It loses coherence at most like a power of k/H times exp(-k/H). In a linear theory with finite noise, the response to it is at most a power times exp(-k/2H). (Theorem 2.)

*"Any response to fine detail is suppressed like this."* **FALSE.** The exponent comes from how long the packet lasts, not from the horizon. A packet of width w in phase is suppressed by about exp(-w^2/2), however large k/H is.

**5. CONJECTURE.** Every invariant D belongs to that family of kernels, so claim 4 holds for those packets in general.

**6. NUMERICAL, with a short derivation that one fresh agent has checked.** On the expanding half alone, a causal spin-2 response with finite, invariant decoherence does exist. So claim 1 fails there. The example is the referee's. It picks out a place, and whether such a response can also share the symmetry is still open. [The example](PROOF.md#an-example-found-by-the-referee)

**7. KNOWN.** The clash of signs behind the blind patterns, and the horizon's steady decoherence.

## How strongly slow packets are suppressed

This table is about claim 4's packets only, and it isn't a limit on the gap. It takes H from a Hubble constant of 67.4 km/s/Mpc and a dark energy share of 0.685. These are powers of ten *in the exponent*, relative to the scale set by the theory's own noise and decoherence.

| Wavelength | k/H | Response to this packet suppressed by | The packet lasts about |
| --- | --- | --- | --- |
| 1 mm | 1.0e30 | 10^(-2.3e29) | 9 minutes |
| 6.3 m | 1.7e26 | 10^(-3.6e25) | 12 hours |
| 1 au | 7.0e15 | 10^(-1.5e15) | 200 years |

Shorter packets behave differently. In the referee's example, with a packet lasting a fifth of a Hubble time, the response is 0.38 of its largest allowed value at k/H = 10 and still 0.22 at k/H = 80 (NUMERICAL).

**An earlier version drew a wrong conclusion here.** It said that the gap "couldn't give a force that depends on where things are within a laboratory, or a solar system". **FALSE as an inference.** It doesn't follow from claim 4. A [later check](HALF-CHECK.md) shows it's right for matter moving steadily and slower than light, in one named family of theories. For other matter we don't know.

## What it means

- **For unification.** The choice found in flat space, "exact relativity or Einstein's gravity, but not both, if gravity is classical", isn't an accident of flat space. It holds in the whole of de Sitter space too. If only the expanding half exists it fails as an exact statement, but the room it leaves looks far too small for Einstein's gravity in a laboratory. None of this shows that gravity is quantum.
- **Quantum noise and classical response are different things.** The quantum graviton's noise in de Sitter space is invariant and positive, and it does decohere static masses. A quantum field can also carry a force, because its response isn't a record. Our theorem is only about records.
- **Against data.** Nothing new to measure. A fully symmetric classical theory on the whole space gives no frame dragging on average, and Gravity Probe B measured [-37.2 ± 7.2 milliarcseconds a year](https://arxiv.org/abs/1105.3456). (That figure was checked against the paper in wave 1.) A single reading rules out only theories whose noise in the drift is small, as [break-t05-34](../break-t05-34/README.md) works out.

## Limits

- It needs the *whole* of de Sitter space for the exact result. A theory that begins at some moment isn't covered. On the expanding half the result seems to be false (claim 6).
- Our universe is only roughly de Sitter, and contains matter. A preferred cosmic frame is exactly the kind of escape the theorem allows.
- D must be finite. The flat-space result that infinite decoherence is "all or nothing" hasn't been redone here.
- One D must cover every pair of sources. The sister folder [break-t05-34](../break-t05-34/README.md) shows how to escape in flat space without that.
- "Traceless source" means one built from a compact potential, or one inside the patch. We expect that to be all of them, and PROOF.md gives a likely route.
- The metric is a small disturbance of a fixed background.

## Check it

```bash
python scripts/verify.py              # one to three minutes
python scripts/least_noise.py         # about a minute
python referee/expanding_half.py      # the referee's example, one to two minutes
```

The first two need NumPy and mpmath, and the first also needs SymPy. The third needs NumPy and SciPy. The first checks the signs in two ways, the blind sources exactly in all helicities, that they pair to zero with quantum kernels, the published horizon scaling, and the exponential suppression of claim 4's packets. The second doesn't use blind sources at all. It computes the least noise each response needs, and finds that causal ones need an unlimited amount. Both include planted cases that must come out the other way.

The limiting arguments in PROOF.md have been checked by hand only, by the agent that wrote them and by the AI referee.

## Closest earlier work

We found no earlier example of claims 1 to 4, and nor did the referee, who searched again for claims 1 to 3. We searched arXiv and the web on 26 December 2026, before and after getting the result. The terms, and what we didn't search, are in [LOG.md](LOG.md).

| Paper | What it has | What this adds |
| --- | --- | --- |
| [Danielson, Satishchandran and Wald, 2301.00026v2](https://arxiv.org/abs/2301.00026) | Section 4, eq (4.9): a held superposition in de Sitter space decoheres at a steady rate, growing as H^5 for gravity. A quantum field. | That rate can't pay for a causal classical response. |
| [Bonifacio, Hinterbichler, Joyce and Rosen, 1812.08167v3](https://arxiv.org/abs/1812.08167) | Section 3.5: spin-2 fields at these special masses aren't expected to be unitary, because of "relative signs between the helicity components". | Used as sources that no invariant decoherence can see, and shown to be enough. |
| [Sun, 2111.04591](https://arxiv.org/abs/2111.04591) | Eqs (4.55) and (4.56): the exact helicity weights. | We use them. Rechecked in two ways. |
| [Loparco and others, 2306.00090v5](https://arxiv.org/abs/2306.00090) | Two-point functions of quantum fields in de Sitter as sums over unitary representations. | Nothing about classical fields there. A proof of claim 5 would start from it. |
| [Strohmaier and Witten, 2303.16380](https://arxiv.org/abs/2303.16380), abstract and introduction | The timelike tube theorem: what quantum fields can measure in one region fixes what they can measure in a larger one around it. The nearest general theorem to our step from later sources. | It covers algebras of quantum fields, not classical records. The larger region doesn't reach back before the first one, which is what we need. |
| [Bednorz and Belzig, 2203.13187v2](https://arxiv.org/abs/2203.13187) | The flat-space sign argument for noise. | De Sitter space. |
| [break-t05-34](../break-t05-34/README.md), this wave | Flat space, any noise, by letting a later source undo the loss. | We copy that step. It gives claim 1 its strength. |

**What would change our mind.** A finite, invariant, positive D that isn't zero on a blind source, a gap in section 3 of the proof, or a causal response on the whole space that passes `least_noise.py`. For claim 6, an error in the referee's example.

## Files

- [PROOF.md](PROOF.md): the proofs.
- [REFEREE.md](REFEREE.md): the AI referee's report, on the version before the corrections.
- [LOG.md](LOG.md): what happened, in order, including mistakes.
- [DEAD-ENDS.md](DEAD-ENDS.md): what didn't work.
- `proposals.jsonl`: what we'd have done next. It was written before the referee's report. If the example in claim 6 holds, the claim proposed there is false.
