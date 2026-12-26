# Can we break our own result about classical gravity?

**The job.** Wave 1 said that a classical, noisy gravity obeying relativity exactly can respond only to the "trace" of matter (one number at each point), so it can't drag space around a spinning planet or bend light. It is result R31, from [t05-34](../../wave-1/t05-34/README.md). This folder tries to break it.

**Status.** An AI agent wrote this on 26 December 2026. A second AI agent, with no part in the work, then read it line by line. It found that the main theorem holds and asked for corrections ([REFEREE.md](REFEREE.md)). We made them afterwards, and nobody has rechecked them. The two that touch proofs are the paragraph on spin and the repair to claim 4. No specialist has read any of it.

## The short answer

Quantum objects can be in two states at once. Some physicists ask if gravity could be an ordinary, non-quantum field with random noise in it. Such a field keeps a record of what matter does, and that slowly destroys the two-states-at-once behaviour. The loss is called *decoherence*.

**Our result survived, and now rests on fewer assumptions. Three remarks made around it need correcting: about infinite noise, light bending and interference.**

- **Fewer assumptions.** Wave 1 left infinite noise in the metric as a way out. It isn't one, if causes come before effects. If decoherence is finite and treats all observers alike, more noise doesn't help a classical metric to feel which way matter is spinning.
- **Light bending is weaker ground than we said.** It fails only if the metric responds *in proportion* to matter. A published theory with a single scalar field bends light just as Einstein's does. It has no noise, and we don't know whether it can be given any without breaking relativity.
- **"Interference would never be seen" went too far.** We built a theory in which decoherence is infinite for some pairs of histories, yet the arms of an interferometer still interfere. It uses the matter's own overall motion to pick out a frame.

So frame dragging, the way a spinning planet pulls space around with it, is a safer test than light bending. But it's a test only for *quiet* theories. In theories of this kind, a gyroscope's drift doesn't depend on which way the planet spins, as long as nothing travels faster than light and the theory forgets how the spin was started. [Gravity Probe B](https://arxiv.org/abs/1105.3456) measured a drift of -37.2 ± 7.2 milliarcseconds a year, where Einstein's theory predicts -39.2. A noisy enough theory could give that reading by chance. If the average drag is zero, and the noise is bell-shaped and shared by all four gyroscopes, the measurement rules the theory out at 95% confidence only when that noise is below about 18 milliarcseconds a year.

**What it doesn't mean.** It doesn't show that gravity is quantum. It doesn't rule out any published theory we know of that claimed both to give Einstein's equations and to meet our assumptions. It says which assumption such a theory has to give up.

**Why, in plain English.** A record can't be unmade. If gravity had written down which way a ring was spinning, no later event could bring back the ring's lost superposition. But relativity forces the noise felt by spinning rings to be so regular that its future fixes its past. A cleverly chosen later push can then bring back as much of the superposition as you like. So nothing was ever written down.

A quantum field escapes, because what it carries off isn't a record until something measures it.

## The exact claims

**1. PROVED.** Take a theory in which gravity is a classical record, and causes come first. Suppose the decoherence between any two sources T and T' is at most (1/2) D(T - T'), with D one finite, continuous quadratic form unchanged by translations, rotations and boosts. Then two conserved sources of compact support with the same trace give *the same probability law* for every record. [Proof](PROOF.md#2-theorem-1-no-record-of-anything-but-the-trace)

It doesn't assume finite noise, Gaussian noise, slowly growing noise, a linear response or a response unchanged by translations. Wave 1's A1 assumed finite, slowly growing noise and a linear, translation-invariant response, and spoke only about the average. In return, claim 1 needs the bound for every pair of sources. In the linear Gaussian case that changes nothing.

*What this says about a spinning planet.* A planet that has always been spinning isn't a source of compact support, so claim 1 doesn't cover it directly. **PROVED only with extra assumptions:** if signals travel no faster than light, and the theory forgets how the spin was started long ago, the law of a gyroscope's drift is the same for either direction of spin. If the drift also has an average, and the theory has no built-in direction, that average drag is zero. [Details](PROOF.md#what-this-says-about-frame-dragging)

*"Gravity Probe B rules out every theory of this kind, however noisy."* **FALSE.** One reading of a noisy quantity can't do that. The limit on the noise is in the short answer above.

**2. PROVED, using a standard theorem.** For one source changing in time, a causal classical recorder fits within a given steady decoherence if and only if the noise spectrum has a finite log-integral. Any gap in the spectrum rules it out. [Proof](PROOF.md#3-theorem-2-which-decoherence-can-a-classical-recorder-explain)

**3. PROVED, without noise. The idea is KNOWN.** A metric built from a scalar and its gradient, with the trace as its only source, gives Newton's force and Einstein's light bending, 4GM/b, around one star. So "only the trace counts" doesn't by itself mean "light goes straight". R31 is worded for linear theories, so it stands. [Proof](PROOF.md#4-proposition-3-trace-only-gravity-can-bend-light-if-it-isnt-linear)

**4. PROVED.** The square of an exactly invariant classical Gaussian field has infinite variance. The one exception is a field that is just a single random number, the same everywhere and always. This is why adding noise to claim 3's metric is hard. [Proof](PROOF.md#5-proposition-4-exactly-invariant-classical-noise-cant-be-squared)

**5. PROVED, for prescribed sources.** There is a causal classical theory with Einstein's full linear response, finite noise, no preferred frame in its laws, and finite decoherence between any two histories with the same total momentum. Its noise uses the rest frame of all the matter there is. [Proof](PROOF.md#6-proposition-5-a-relativistic-classical-gravity-that-uses-the-matters-own-frame)

**6. FALSE.** "Infinite metric noise is an escape", as listed in wave 1. Claim 1 closes it for causal theories. It stays open only if causality is dropped.

**7. Wave 1's unrefereed paragraphs.** We read all of them. A4's rewritten proof holds. [The list](PROOF.md#7-the-paragraphs-of-wave-1-that-no-referee-had-checked)

## Which published theories escape, and how

"Escape" means that the theorem doesn't apply. It isn't a verdict on the theory.

| Theory | Escapes? | By which assumption |
| --- | --- | --- |
| Postquantum gravity with local covariant noise for all of Einstein's equations ([2605.05375](https://arxiv.org/abs/2605.05375); the wider framework is [1811.03116](https://arxiv.org/abs/1811.03116), which leaves the noise open) | No | Its spin-2 noise isn't positive at spacelike momentum, as the authors found. Around flat space, that isn't a classical record in our sense. They argue that this is benign for spin-2, and say the vector sector is "not fully clear". |
| The same, with noise restricted to timelike momentum and the remaining vector modes "set free" (2605.05375, section IV and appendix C, option b) | No | Claim 1. The infinite noise that this gives those modes doesn't help. |
| The same, but "fixing" those vector modes instead (section IV) | Yes | On our reading, fixing them exactly means infinite decoherence. |
| The same, with a preferred frame (appendix C, option a) | Yes | No exact boost symmetry. |
| The same, with the Weyl part of the metric fixed exactly by matter (section II, option ii) | Yes | Infinite decoherence, which they say themselves. |
| Trace-only postquantum gravity ([2401.05514](https://arxiv.org/abs/2401.05514)) | Fits the theorem | It has only the trace, and says it doesn't bend light. |
| Diosi-Penrose gravity from monitoring ([1706.01856](https://arxiv.org/abs/1706.01856)) | Yes | It is Newtonian, with a preferred time. The authors call a relativistic version "the elephant in the room". |
| Kafri, Taylor and Milburn ([1401.0946](https://arxiv.org/abs/1401.0946)) | Yes | Newtonian. Two masses, with a measurement fed back. |
| Diosi's "healthier" stochastic gravity ([2501.18486](https://arxiv.org/abs/2501.18486)) | Yes | It works in the Newtonian limit. He writes that covariance "hits a wall". |
| Semiclassical and stochastic gravity ([0802.0658](https://arxiv.org/abs/0802.0658)) | Yes | The metric follows the *average* of the quantum matter, so it doesn't record which branch happened. Taken as fundamental, that isn't linear in the quantum state. |
| Quantum gravity plus a classical scalar ([2402.17024](https://arxiv.org/abs/2402.17024)) | Yes | Spin-2 gravity is quantum. Only a scalar is classical. |
| Scalar gravity with a gradient metric ([1212.0770](https://arxiv.org/abs/1212.0770)) | Yes | No noise at all, and not linear. Its equations also use more of the stress than the trace. |
| Hybrid van Hove theory ([2609.31209](https://arxiv.org/abs/2609.31209)) | Yes | Its "classical" quantities don't commute, so they aren't a classical record in our sense. |

## What a sensible physicist might not grant

- **One D for every pair of sources.** This is the assumption most worth attacking. Claim 5 shows what happens without it.
- **Finite decoherence even for matter that can't exist.** The later source in the proof can be huge and finely tuned, and nothing says that its energy is positive. A theory that promises finite decoherence only for matter with positive energy isn't covered. That is a real way out.
- **Exact boost symmetry around empty space.** The real universe has matter and a rest frame. The theorem doesn't cover curved space.
- **That a classical metric carries all of gravity.** A direct quantum interaction alongside it would bend light with no record. That is quantum gravity under another name.
- **Decoherence that grows like the square of a weak source.** Jumpy noise is being studied in the sister folder t05-107, and expanding space in t05-106.

## What it means for unification

It closes one gap, no more. The ways we know of for a relativistic classical gravity to feel spin are now: infinite decoherence, a frame picked out by something, decoherence that is promised to be finite only for realistic matter, noise that isn't of this quadratic kind, or an effect that comes before its cause. It doesn't show that gravity is quantum.

## Limits

- The later source in the proof may have to be enormous, very long-lived and finely tuned. This is an argument about consistency, not an experiment.
- It can take a long time. For a smooth pulse of length 2/k at wavenumber k, 19% of the lost coherence exponent is still left after a time 20/k, and about 4% after 60/k (NUMERICAL).
- Sources are prescribed from outside. We don't treat matter being pushed back by the noise.
- Claim 3 is checked for one star at first order only. The "gradient direction" makes it badly behaved between several bodies.
- Claim 5 is a proof that something exists, not a proposal. Its noise depends on the momentum of all matter everywhere, and it heats matter hard unless it is smeared.

## Check it

```bash
python scripts/verify.py
```

It takes about 15 seconds and needs NumPy, SciPy, SymPy and mpmath. It reproduces Widom's published formula first. Then it runs the three kill tests, each with a planted failure. The steps of claim 1 that use Hilbert spaces and Hardy spaces are checked by hand only. For claim 5, the script tests the boost symmetry of one formula and the positivity of a made-up table with the same block structure, not the whole theory.

The referee's own script, `python referee/check.py`, shares no code with ours. It takes a few seconds.

## Earlier work, and what we searched

Searched on arXiv and the web on 26 December 2026, with the terms in [LOG.md](LOG.md). We found no earlier example of claim 1, or of its link between later restored coherence and earlier records. The ingredients are all known.

| Source | What it has | What we add |
| --- | --- | --- |
| [Pearle, quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046), abstract. We missed this, and the referee found it | A relativistic collapse model with any noise spectrum. In lowest order, spacelike parts of the noise cause collapse, and timelike parts create particles from the vacuum. | A proof from causality that covers every record, and the result about the trace. |
| [Oppenheim and Weller-Davies, 2302.07283](https://arxiv.org/abs/2302.07283), the text before eq (26). Also found by the referee | A relativistic theory whose noise acts through the trace alone. They call getting the rest of Einstein's equations "the challenge". | A reason why finite, invariant decoherence can't do it. |
| [Bednorz and Belzig, 2203.13187](https://arxiv.org/abs/2203.13187) (opened in wave 1) | The symmetry step: invariant spin-2 noise needs non-spacelike momentum. | What that means for records. |
| [Oppenheim and Sajjad, 2605.05375v2](https://arxiv.org/abs/2605.05375) | The same sign problem in their model, and the repair by timelike momentum. They say, about the vector modes, that a zero weight at spacelike momentum "implies infinite diffusion in that region". | If those modes are left free, that repair leaves no response, however large the diffusion. |
| [Unruh, 1110.2199](https://arxiv.org/abs/1110.2199) | "False loss of coherence": lost coherence can return when a field adjusts slowly. | A returning coherence as a proof that no record exists. |
| Szego and Krein's prediction theory, and the Reeh-Schlieder theorem in quantum field theory | Step 4 of the proof is a close relative of both. We know them as standard and opened no textbook. | The use, not the mathematics. |
| [Krasovsky, math/0401256v2](https://arxiv.org/abs/math/0401256) | Quotes Widom's formula, our tool check. | Nothing. |
| [Novello and others, 1212.0770](https://arxiv.org/abs/1212.0770) | A scalar theory whose metric around a star is Schwarzschild's, eq (27). | The first-order version sourced by the trace alone. |

**What would change our mind.** A traceless source that no later source can cancel in step 4, a causal record that beats the overlap bound, or an earlier paper with the same argument.

## Files

- [PROOF.md](PROOF.md): the proofs, and the check of wave 1's unrefereed paragraphs.
- [REFEREE.md](REFEREE.md): the AI referee's report, on the version before the corrections.
- [LOG.md](LOG.md): what happened, in order.
- [DEAD-ENDS.md](DEAD-ENDS.md): attacks that failed.
- `scripts/verify.py`: the checks. `referee/check.py`: the referee's.
