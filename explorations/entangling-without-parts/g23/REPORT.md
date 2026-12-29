# Hostile referee's report on Gravity 23

**29 December 2026. By Claude Opus 5.6, brought in cold.** I read the paper and worked through its proofs before opening the project's own search notes and model list. I haven't read its earlier referees' reports. No specialist has checked this report, and nobody has refereed it. Line numbers are those of `papers/gravity/gravity-23/manuscript.tex`, version 2.

## Verdict

**Correct with repairs.** I found no false theorem. All three proofs hold as written, apart from one small gap in Lemma 1. The numbers I recomputed agree. What needs repair is the message:

1. **"If gravity isn't quantum, it's hard to hide" is FALSE as a summary.** The paper's own equation (sound), line 284, hides it. The preferred frame sits where no experiment looks, and by the paper's own account every test it tries is passed.
2. **Theorem 1 says almost nothing about gravity.** Part (b), the only part that gives a steady rate, covers forces that make *single* bosons. Gravity makes pairs. Part (a) can't tell steady glow from switching on (lines 100 and 124 say so).
3. **"Classical record" in Theorem 3 is a narrow class.** It leaves out the paper's own flash model, which is a classical message with a relativistic average pull and a finite average glow. Table 2 doesn't say so.
4. **A key source is missing.** Cline, Jeon and Moore (2003) used the same method for the 0.7 MeV number. The project's notes call them "the closest in method". The paper never cites them.

The best result is **Theorem 3**. It's sound, simple and usable. It should lead the paper, and I'd cut the rest to support it.

**It doesn't meet the project's bar for a breakthrough.** It's a useful constraint for the small community that builds or tests hybrid theories of gravity.

## 1. What the theorems say, with every assumption

### Theorem 1 (line 82)

*In words.* Some agent turns states of matter 2 into states of matter 1, by a linear, positive, shift-invariant map that can't entangle. Suppose that a superposition of "nothing" and "something" in matter 2 gives matter 1 an interference signal of size at least r. Suppose the extra heat is at most q, and that both hold for every boosted copy that fits in the run. Then at least of order T^d particles per unit volume come out when nothing went in.

*Stated:* linear, completely positive, passes the partial-transpose test with a helper qubit, shift-invariant, flat space, free particles out, conditions on the packets.

*Hidden, or easy to miss:*

- **Matter 1, matter 2 and gravity start independent.** The map L acts on states of matter 2 *alone*. See section 2.
- **The state must stay coherent with the vacuum until gravity acts.** Part (b) needs that for half the run, however long the run is. A source that responds linearly can do it. One that gets scattered or counted can't: its response fades as exp(-Γt/2) (NUMERICAL, `decoherence_gap.py`). Energy density is of the second kind for slow matter. So any steady loss of coherence of that kind breaks (b)'s assumption. The authors say they have no example with interacting particles (line 126). This is probably why.
- **The size isn't mentioned.** With r of order (Planck length / 52 µm)² = 1e-61, part (a)'s floor over the age of the universe is about **1e-18 particles per cubic metre** (order of magnitude only). "At any coupling" is true, but the floor goes as the square of the coupling. For gravity it can't be seen.

### Theorem 2 (line 151)

*In words.* At lowest order, suppose random kicks act on one kind of matter at a time and can't entangle. If the pull is causal and relativistic, and the drag on the pushing species is relativistic too, then the total vacuum rate isn't both finite and first order.

*Hidden:* the kicks are linear in local sources, there's a common range of pair masses, and the drag is finite on patches. "No joint kicks" is the assumption that carries the weight, and the paper says so.

**The best-known model isn't covered.** Diósi and Penrose's model *can* entangle ([2411.02287](https://arxiv.org/abs/2411.02287)). On 23 December 2026 Layton and Panella showed that this holds even without smearing ([2612.39828](https://arxiv.org/abs/2612.39828)). The project's notes know that paper, but the manuscript doesn't cite it. So "can't entangle" isn't the same as "classical", and only Theorem 3 reaches relatives of that model.

### Theorem 3 (line 164)

*In words.* At order G, let gravity be a classical field that matter feels, noise included, with a linear average response. Let all other noise be independent of it. Then light of pair mass √s comes out of the vacuum at least at a set rate, G s for Einstein's response. A relativistic response makes the sum over boosts infinite.

*Hidden:*

- Matter couples *linearly* to the record. Flash models with random-sign pushes don't.
- Matter has no other direct force that depends on the record.
- The response to light at timelike momentum (real pairs) is assumed. Every test of Newton's law is at spacelike momentum. The paper says this (line 276, b), but the abstract and README are softer.
- The vacuum is statistically steady over the time a pair takes to form.

### Does treating matter and gravity as separate systems matter?

**It matters for Theorem 1, and it doesn't hurt Theorems 2 and 3 at the order they work at.**

- **Theorems 2 and 3: no harm (PROVED at order G, by the short argument here).** On shell, matter's stress tensor is conserved. So its pairing with the field doesn't depend on the gauge, and only the parts at right angles to P enter. Those are what the paper uses.
- **Theorem 1: exact constraints empty it (PROVED under the stated premise).** Suppose gravity is classical and its constraint holds with no noise. Then the field far away records the total energy. A state with something in it, and energy above zero, is told apart from the vacuum perfectly. The interference term is zero, so assumption (iii) fails. Theorem 1 needs a noisy constraint, or weak coupling.
- **For Theorem 3 the constraints close a door (PROVED at linear order, given Lemma 4).** Conserved noise has 6 parts at each timelike P. If the constraints of even *one* frame hold exactly, only 3 can be noisy (rank count, `delay_and_scale.py`). The momentum constraint then reads matter's momentum flow with no error. Lemma 4 needs 4M𝒟 ≥ |F|², so M = 0 leaves no finite 𝒟. The glow is infinite in *each* such direction, before any sum over boosts. **So the noise has to break the constraints.** The paper never says this, and should. Oppenheim and Sajjad hit trouble in the same place. Their unbounded sector is "an off-shell vector mode", which they say corresponds "to the momentum constraint" ([2605.05375](https://arxiv.org/abs/2605.05375), introduction).
- **Different regions as independent:** no proof uses that. They use only shift-invariance, and particle numbers that add.

## 2. The key steps, redone

| Step | Result | Label |
| --- | --- | --- |
| Lemma 1, line 53 | The block matrix, the trace step and Cauchy–Schwarz are right. In endless space a steady glow isn't a normal state of Fock space, so R = P^½WQ^½ should be applied to the *modes g and h only*. One sentence fixes it | PROVED, small gap |
| Equation (mu), line 90 | Follows | PROVED |
| Lemma 2, line 351 | Follows. My test in 3 dimensions reached at most 0.30 of the bound | PROVED |
| Theorem 1(b), equation (rate) | I rederived the constant 1/[2E(2π)^(d+1)w] | PROVED |
| Lemma 3, line 139 | The corner element and both positivity conditions are right | PROVED |
| Theorem 2, line 153 | Follows. The drag must be finite on patches | PROVED |
| Lemma 4, line 160 | An exact test with a different method gives \|F\| − Im F to 4 figures | KNOWN |
| Theorem 3, line 164 | Follows. The factor 8πG/P² is the right one for the spin-2 part: with spin 0 it gives Newton's 4πG | PROVED at order G |
| Proposition 3, line 233 | The identity (\|g\|+Im g)(\|g\|−Im g) = (Re g)² and the sum rule are right | PROVED |

Not rechecked: Propositions 1 and 2, the claims for filter (sound), the corollary's use against data, Lemma 5's numbers, and the order G² claims, which rest on notes I didn't open.

### Attempts to break it

- **Infinite or just not zero?** For Theorem 3 it's infinite, because each boost adds the same amount. But no universe is endlessly old. A finite form is stronger and easier to use. With Einstein's response up to pair mass m₀ and total pair energy E, the power is at least **G m₀⁴E³/[6(2π)³]** (E ≫ m₀). For m₀ = 3.8 meV, empty space would make its own critical density in one Hubble time once E passes about **0.38 GeV**. So "infinite" isn't doing the work.
- **Low energies and smearing.** The rate G s vanishes at small s. Smearing the noise relativistically doesn't help, because the bound depends on the average response. At P² = 0 the bound can't be met by steady noise. The paper flags that.
- **Memory.** It gives no escape from Theorem 3. A causal, relativistic response is analytic, so it can't vanish on a stretch of timelike momentum. This is the paper's real insight, and Caponi has half of it (section 4).
- **State-dependent gravity (Schrödinger–Newton).** Escapes, being nonlinear. Listed.
- **Postquantum classical gravity.** Covered *if* a positive version keeps a relativistic average. In Appendix C of 2605.05375 the authors claim Einstein's law only in the "quasi-static limit". The paper is fair about this.
- **Diósi–Penrose.** Slow matter only, so outside. A relativistic version would meet Theorem 3, not 1 or 2.
- **Stochastic gravity (Hu, Verdaguer and others).** Missing from Table 3, and a reader will look for it. In my reading it's outside: it's a mean-field approximation to quantum fields, nonlinear in the state, and its noise acts at order G².
- **A classical field with its own dynamics.** Covered. Its free noise only adds to M, and its damping is in Im F.
- **A classical message that isn't a linear field.** This is the real hole, and the paper built it: Proposition 1. It's for a scalar with a mass gap, at first order, with heat growing as γ⁴. Even so, it shows that a general claim about "classical gravity" is FALSE at first order without a condition on heat.

## 3. Numerical checks

All scripts are mine, share no code with the paper, and take from 1 second to a minute.

| Quantity | Paper | Mine | Script |
| --- | --- | --- | --- |
| Lemma 1 on 1,500 random maps that can't entangle | ≤ 1 | worst 0.25. Swapping the species breaks it, as it should | `lemma1_lemma2.py` |
| Oscillator example: glow/κ², response/κ | 1, 1 | 0.998, 0.998 | same |
| Lemma 3 on explicit random generators | no violation | 0 in 454 that pass the test. Largest ratio 0.95 | `lemma3.py` |
| Least total noise at drag 0, 0.5 and 2 | 1, 0.618, 0.236 | 0.999, 0.617, 0.266 (search not fully converged) | same |
| Least heating, watched oscillator with a lagging force, four lags | \|F\| − Im F | 0.9489, 0.6823, 0.2070, 0.0038 against 0.9489, 0.6826, 0.2071, 0.0038 | `record_noise.py` |
| Sum over polarisations, squared size of T | 2s² | 2.000 s² | `light.py` |
| Highest pair energy the sky allows, 52 µm | about 0.7 MeV, boost 2e8 | 0.71 MeV, 1.9e8 | same |
| The same at 40 µm | not given | 0.52 MeV | same |
| Least average delay, 40 and 52 µm | 5.9e-22 and 4.4e-22 s | 5.93e-22 and 4.40e-22 s | `delay_and_scale.py` |
| Pulsar limit on the delay | 1e-28 s | 9.5e-29 s | same |

NUMERICAL. The X-ray fit is from the paper's own source ([astro-ph/9903492](https://arxiv.org/abs/astro-ph/9903492)), and I checked its coefficients there. Above 100 MeV I extended that fit instead of using the Fermi data.

## 4. Earlier and competing work

Searched on 29 December 2026: arXiv (listings from 15 October), INSPIRE (papers citing 2605.05375, 2404.07723, 2412.04839 and 2603.26075, plus three full-text searches) and the web. Zenodo's search refused me, so I covered it only through a web search. **I found no earlier example of the same dichotomy.** Two of the full-text searches returned nothing at all, so the words may have been wrong.

**The closest:**

- **Caponi, [Zenodo 25095781](https://zenodo.org/records/25095781).** I read the PDF. Open question 4 says: "A dark vacuum then needs a gravitational response that vanishes at all timelike four-momenta. No response with one-sided time support ... can do this". And: "If this is right, the glow is forced in record-sourced models". **That's the core of Theorem 3, minus the proof and the sum over boosts.** Line 326 calls this argument tentative and among Caponi's open questions, which is accurate. But it's buried near the end. It belongs beside Theorem 3.
- **Cline, Jeon and Moore, [hep-ph/0311312](https://arxiv.org/abs/hep-ph/0311312).** Vacuum decay through gravity, a frame-dependent cut-off, and the measured gamma-ray sky. Their abstract limits the cut-off to about 3 MeV, and says that theories with a Lorentz-conserving cut-off "are completely excluded". **Not cited in the paper. This must be fixed.** Three notes in `joining-up` credit them, and so does the code. The physics differs (ghosts, not classical gravity), but the method doesn't.
- **Piccione and Bassi, [2502.04996](https://arxiv.org/abs/2502.04996).** A hybrid Newtonian model built to keep the vacuum stable. They say that a hybrid theory should. It's also the nearest published case of "gravity acting only on particles already there". Not cited.
- **Garriga and Vilenkin, [1202.1239](https://arxiv.org/abs/1202.1239).** Equation (7) does have the rate growing as (µt)². The credit is right.
- **Fabiano and others, [2603.26075](https://arxiv.org/abs/2603.26075).** Least noise for slow, Galilean matter. The credit is right.
- **Braccini and others, [2611.38148](https://arxiv.org/abs/2611.38148), 27 November 2026.** A noise floor for all continuous, memoryless classical theories of slow matter, tied to experiments. **This is the main competition for the reader's attention.** It gives a floor that can be looked for. The paper doesn't cite it.

**Credits I checked against the source, all right:** Verch and Werner's Definition 3.1, Falcone and Conti, Myrvold ("infinite particle production per unit of time"), Diósi ("infinite rate of heating at each" location), Lee and others (52 µm, and 38.6 µm at 95%), Kramer and others (1.3e-4 at 95%), Oppenheim and Sajjad's Appendix C, and Trillo and Navascués. I didn't check the other references.

## 5. One usable theorem

> **Theorem.** In flat space, let matter feel a classical field h = F∗T + noise. Let the average response F be linear, causal and steady. Let any other noise be independent of h. At order G, the vacuum then emits photon pairs of four-momentum P and mass √s at a rate at least (|F₂| − Im F₂)s²/8π per unit volume, time and d⁴P/(2π)⁴, where F₂ is the spin-2 response. For Einstein's F₂ this is Gs. If F₂ is Lorentz-invariant and not pure friction, the total is infinite, whatever frame the noise has. If F₂ is Einstein's only for √s < m₀ and pair energy below E ≫ m₀, the power per unit volume is at least Gm₀⁴E³/[6(2π)³].

(116 words. The last sentence is my addition: a one-line integral of the rate Gs. PROVED given Theorem 3, not refereed.)

**Exceptions:**

1. Gravity is quantum, or acts through a direct force as well as a record.
2. The law isn't linear in the quantum state.
3. The noise is tied to the record.
4. The record acts by flashes or random-sign pushes, not as a linear field.
5. The average response has a rest frame.
6. The average response links only particles already present, at the cost of a small breach of causality.
7. The average response is pure friction.

### What would an experiment have to see?

**The theorem alone can't be tested by one experiment.** It joins two things, and either can be true.

- **The glow.** A photon background whose *number per unit energy* is nearly flat up to a cut-off, unlike any ordinary source. Its source would be steady in time and tied to volume, not to matter. At 52 µm, the present X-ray and gamma-ray sky already limits the cut-off to total pair energies of about **0.7 MeV** in the cosmic frame. In a laboratory it's hopeless: about 6e-6 pairs per cubic metre per billion years, for a cut-off of 1 MeV.
- **The frame.** Gravity's average response to light would have to differ from Einstein's at pair masses below 4 meV and total energies above about 0.7 MeV. **I know of no way to measure that directly.** In the simplest models, a filter on one clock, it shows up as a delay of at least 5.9e-22 s. The double pulsar allows 1e-28 s, so those models are excluded, on the paper's conditions. Filter (sound) escapes, by the paper's figures.
- **Entanglement through gravity.** Seeing it would remove Theorems 1 and 2's starting point. It wouldn't by itself remove Theorem 3's, since some classical records can entangle. *Not* seeing it wouldn't confirm a glow.

## 6. How much it matters, and what would make it matter more

**Honestly:** a solid, specialist constraint. It tells people who build hybrid theories that putting the rest frame in the noise alone won't work. Theorem 3 adds a proof and the boost sum to an argument that Caponi had published as an open question. That's a real step, but a modest one. "Relativistic noise heats the vacuum without limit" has been known since 1990. Most physicists would say "I thought so".

**The one extension that would make many physicists care:** prove it for *every* causal theory in which gravity carries only classical messages and its source is energy. That means closing exceptions 3 and 4, or finding a theory that uses them. The result would read: "Classical gravity, with Einstein's average law and local energy as its source, must fill space with light or cook ordinary matter, at a rate already excluded."

- **What would kill it:** a version of Proposition 1's flashes with energy as the source and bounded heat. **Try that first.** Proposition 1 shows that the claim needs a heat clause. Line 219 has only a sketch that slow matter heats without limit.
- **How hard:** hard. CONJECTURE: it's true with the heat clause. Energy density isn't a positive operator, light has no mass gap (so the look-back trick fails), and positivity has to hold beyond lowest order.
- **It still wouldn't close exception 5.** Filter (sound) shows that a frame in the average can hide. No theorem of this kind can prove gravity quantum.

**A smaller step, much easier:** write out the average equations and the vacuum light for the preferred-frame theory in Oppenheim and Sajjad's equation (C1), for every allowed coupling. That turns "yes, if" in Table 3 into "yes" or "no" for a published theory. It would interest the group that built it.

## 7. Repairs, in order

1. **Cite Cline, Jeon and Moore** where the 0.7 MeV number is derived (line 174).
2. **Change the headline** here and in the root README. Suggested: "If gravity is a classical field with independent noise, a preferred frame in the noise isn't enough: the average law needs one too, or empty space shines."
3. **Lead with Theorem 3.** Move Caponi's credit beside it.
4. **Say in the abstract that Theorem 1(b) doesn't cover gravity,** which makes pairs, and give the 1e-18 figure or one like it for 1(a).
5. **Table 2:** list flashes as an escape from Theorem 3 as well, or define "record" as a field that matter feels linearly. The same goes for a direct force.
6. **Add the constraint remark:** the noise must break gravity's constraints.
7. **Replace "infinite" by the finite formula** wherever data are discussed.
8. **Cite** 2612.39828, 2611.38148 and 2502.04996, and add stochastic gravity to Table 3.
9. **Lemma 1:** say that P, Q and R are restricted to the two modes.

## What this leaves open

- Can flashes driven by energy density keep both the vacuum and slow matter quiet? If so, the extension is dead, and there's a new kind of classical gravity to test.
- What does noise that breaks the momentum constraint do to slow matter? Section 1 says a classical theory must have it. Is there a least amount, and does Lunar Laser Ranging or LISA Pathfinder already limit it?

## Running the checks

~~~sh
python3 lemma1_lemma2.py; python3 lemma3.py; python3 record_noise.py
python3 light.py; python3 delay_and_scale.py; python3 decoherence_gap.py
~~~
Outputs are in the `.out` files beside them.
