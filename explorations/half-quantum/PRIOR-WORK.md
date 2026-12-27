# Has anyone already done this?

*Search done on 26 December 2026 by one AI agent, before any proof was tried. No specialist has checked it. Lines marked "our reading" haven't been checked by anyone else.*

## Verdict

Version 1 of the claim in the [README](README.md) is really three claims.

| Part | Verdict |
|---|---|
| **The idea.** Quantum waves with a classical static pull make no sense | **KNOWN**, as an argument. Two papers ask this exact question and answer it: [2112.10798](https://arxiv.org/abs/2112.10798) (section 5) and [2207.03138](https://arxiv.org/abs/2207.03138) (section V) |
| **No noise, ordinary relativistic quantum theory.** Coupling g² to gravitons gives a coherent static pull of size g² | **Simple corollary** of textbook scattering theory. It's close to [2108.06320](https://arxiv.org/abs/2108.06320) read backwards. As worded it's also **false**, because a repulsive force can cancel the pull (see below) |
| **With noise.** A number linking how quantum the waves are to how much the static pull must entangle | **We found no earlier example.** But the noise bounds it needs are published, so it may be a short step once "how quantum" is defined |

**Our advice: don't try to prove version 1.** The safe part is known. The new part depends on a definition that nobody has pinned down. A stronger question nearby does look open. It's at the end.

## The three closest papers

### 1. Danielson, Satishchandran and Wald, [2112.10798](https://arxiv.org/abs/2112.10798). Opened.

**What it has.** This is our claim, argued in words. Section 5 takes two statements: (i) Alice's particle emits entangling gravitons, and (ii) Bob's apparatus gets entangled with it through the Newtonian field. It says both must hold or neither. The half we care about reads:

> "Conversely, suppose (i) holds [...] but suppose that (ii) fails [...] this would imply that Bob is unable to interact with quantized gravitational radiation in any way that results in entanglement. This would not make sense in any theory where quantized gravitational radiation can be produced."

**Its scope.** The authors say the argument is "strictly valid only within the protocol of the gedankenexperiment". There, Bob measures within the light travel time to Alice. The abstract and conclusion stress the other direction, from Newtonian entanglement to gravitons.

**What version 1 would add.** Slow masses left alone, outside that protocol. A number. An allowance for noise. A stated list of assumptions.

### 2. Christodoulou, Di Biagio, Howl and Rovelli, [2207.03138](https://arxiv.org/abs/2207.03138). Opened.

**What it has.** Section V is headed "Can the radiative modes be quantum and the longitudinal modes be classical?" It answers: "A moment of reflection shows that this would lead to contradictions." It gives two reasons.

- **Gauss's law.** One classical field shared by all branches of a superposition "would violate the Gauss law in at least one branch".
- **The split isn't physical.** Section IV says dividing the field into static and wave parts "is not Lorentz invariant: it depends on the frame in which it is done". That is the seed idea of T05-31.

In Coulomb gauge the static field is made of matter operators (equations 12 to 15). So it's quantum because matter is.

**Its scope.** Standard linear theory with an exact Gauss law. A noisy classical theory can break that law, and the argument doesn't cover it. There is no number.

**What version 1 would add.** Models where the constraint fails or is noisy, and a size.

### 3. Carney, [2108.06320](https://arxiv.org/abs/2108.06320). Opened.

**What it has.** The reverse direction. With a unitary, Lorentz-invariant S-matrix, a coherent Newtonian potential needs massless bosons coupled with strength √G times mass. Section 2.2 (equation 13, figure 4) shows that the residue of the exchange pole equals the product of two emission amplitudes.

**Why that nearly gives our claim.** That equality can be read either way (our reading). If matter emits a boson with strength g, unitarity puts a pole of strength g² in the exchange amplitude. At low speed that pole is a 1/r potential. Section 3.1 (equations 15 to 17) does the forward sum for ordinary gravitons.

**Its scope.** It assumes a closed, unitary system. It says so: "the specific unitarity assumptions used in this paper could be too strong".

**What version 1 would add.** Only the noisy case. The rest is this result turned round.

## Other close work

| Paper | What it has | What it leaves |
|---|---|---|
| Miki, Li, Ma, Liu and Chen, [2611.17642](https://arxiv.org/abs/2611.17642) (13 November 2026). Opened | Section VI.B links wave emission, static pull and noise in one linear model. Equations 75 to 81 tie the field's response to its commutator, and set a floor on force noise from wave emission: S ≥ 2 times the size of Im G. Equation 92 is the no-entanglement bound for local classical models | It doesn't ask our question. Its models are linear. It doesn't bound the static pull using the waves |
| Fabiano, Fujita, Matsumura and Carney, [2603.26075](https://arxiv.org/abs/2603.26075). Opened | How quiet a Newtonian pull can be before it must entangle. Equation 26: two equal oscillators entangle if the force noise is below 4Gm²/d³. It credits Kafri and Taylor with an earlier, less general form | Slow masses only, and evolution with no memory. It says nothing about waves |
| Sugiyama, Matsumura and Yamamoto, [2206.02506](https://arxiv.org/abs/2206.02506). Opened | A number, for electromagnetism. Equation 34: Γ_A Γ_B ≥ Φ²/16. The Γs are coherence losses and Φ is the phase from the delayed field. Equation 38 suggests the same form for gravity | It assumes a quantum field from the start |
| Belenchia and others, [1807.07015](https://arxiv.org/abs/1807.07015). Opened | The thought experiment behind paper 1. It needs both quantised radiation and vacuum fluctuations to stay consistent | Rough estimates, one protocol |
| Baym and Ozawa, [0902.2615](https://arxiv.org/abs/0902.2615). Opened | Bohr's version for electromagnetism: if a Coulomb field can reveal a particle's path, its radiation must be quantum. They say it doesn't carry over to gravity, because the fringes would be finer than the Planck length | Runs from static field to waves, not our way |
| Weinberg, [Phys. Rev. 138, B988 (1965)](https://doi.org/10.1103/PhysRev.138.B988). **Not opened.** We saw only a search summary of the abstract | Derives Maxwell's and Einstein's equations from Lorentz invariance of the S-matrix for massless particles. Coulomb-like direct terms appear in the interaction | Read this before claiming anything about the noise-free case |

## Who disagrees, or has a counter-model?

**We found no relativistic model with quantum waves and a classical static pull between two quantum masses.** These come nearest.

- **Moreira and Céleri, [2602.22517](https://arxiv.org/abs/2602.22517).** Opened. It uses a graviton bath and a classical Newtonian potential together. But the potential comes from a heavy outside body, used as an approximation. It doesn't propose this as a law of nature.
- **Anastopoulos and Hu, [1804.11315](https://arxiv.org/abs/1804.11315).** Abstract only; the PDF wouldn't open. They say Newtonian entanglement is "agnostic to the quantum or classical nature of the gravitational true degrees of freedom". That cuts the link between static field and waves, but offers no half-quantum model.
- **Fragkos, Kopp and Pikovski, [2206.00558](https://arxiv.org/abs/2206.00558).** Opened. They say entanglement can be described with mediators or as a non-local process, so it says little about mediators.
- **Martín-Martínez and Perche, [2208.09489](https://arxiv.org/abs/2208.09489).** Opened. Their "quantum-controlled classical field" entangles masses with no quantum degrees of freedom in the field. That's the opposite half: a coherent pull without quantum waves.
- **Mitrakos, Papageorgiou, Perche and Christodoulou, [2601.03214](https://arxiv.org/abs/2601.03214).** Opened. They dispute paper 1's picture. Section VIII finds no "duality" between emitted radiation and entangling phases. They conclude: "There is nothing contradictory if Newtonian entanglement is detected and gravitons do not exist." They don't discuss the converse.
- **Rydving, Aurell and Pikovski, [2107.07514](https://arxiv.org/abs/2107.07514).** Opened in part. They say quantised radiation is "redundant" for solving the paradox.
- **Oppenheim and Sajjad, [2605.05375](https://arxiv.org/abs/2605.05375).** Abstract and introduction only. Waves and static field are both classical and noisy here. So it isn't half quantum, and version 1 wouldn't touch it.

## Three problems with version 1 as worded

**1. A repulsive force can cancel the pull.** The README lists this as a possible kill. It already happens in well-studied theories. [1906.02206](https://arxiv.org/abs/1906.02206) (section 2.2, opened) says "the force between identical BPS states is zero". Its equation 4.3 shows how: gauge repulsion cancels attraction from gravitons and scalars. Those theories have ordinary quantum gravitons. So "the static pull must entangle at a rate of at least g²" fails there. The claim needs to rule out long-range repulsion, or talk only about the gravitons' share.

**2. "Matter emits and absorbs single gravitons" is ambiguous.** If it means detector clicks, the claim has no footing.

- Carney, Domcke and Rodd ([2308.12988](https://arxiv.org/abs/2308.12988), opened) say the signal "could just as well be explained via classical gravitational waves". They say tests that would settle it are "likely impossible to perform in practice".
- The proposal to detect single gravitons ([2407.11929](https://arxiv.org/abs/2407.11929), opened in part) agrees that stimulated clicks aren't proof of quantisation.

If it means coherent emission in a closed quantum theory, the answer is nearly built into the assumption. The interesting ground is in between.

**3. The spectrum alone can't tell quantum from classical.** This is our reading of 2611.17642, unchecked. A classical field also has a static response and loses energy to waves, and the same function sets both. In that paper the operator relation in equation 83 comes from the sensors, whatever state they're in. What separates the classes is noise and correlations. So an argument from "the same function sets both" won't be enough once noise is allowed.

## What experts would call folklore

- The static field and the waves are parts of one field, and the split depends on the frame.
- One-graviton exchange gives Newton's potential, with a strength fixed by the emission amplitude.
- In a healthy theory, spin-2 and spin-0 exchange attract, and like charges repel under spin-1.
- You can't make part of a closed interacting system quantum and leave the rest classical without adding noise.

A paper that proved only these would probably be sent back as known.

## What's still open and would matter

**The question.** Drop unitarity, but keep relativity and local signalling. Suppose gravitational waves can carry quantum information between two distant labs, meaning the channel they provide doesn't destroy all entanglement. Must the static pull also be able to carry it? If so, how much noise at bench frequencies is allowed, given the noise at wave frequencies?

It's stronger than version 1 in two ways. It defines "quantum" by what the waves can do, not by assuming gravitons. It also asks whether quiet waves force a quiet static field. Lorentz invariance alone may not do that: a noise kernel can differ between wave momenta and static momenta (our reading, unchecked). A model using that gap would be as useful as a theorem.

**Evidence that it's open**

- Carney (2108.06320) on theories that aren't unitary: "Making a precise statement about gravitons in this context is a difficult problem left to future work." And: "Construction of or no-go statements about such a model would be extremely valuable."
- We read the titles of all 114 papers INSPIRE lists as citing it. None suggests this is settled. The newest bounds (2603.26075, and [2611.38148](https://arxiv.org/abs/2611.38148) from its abstract and a word search) treat slow masses.
- 2112.10798 limits its own argument to one protocol, and 2601.03214 disputes that argument.
- Rydving and others say a thought experiment "in clear favor of the necessity for a quantized gravitational field" still "remains lacking".

**A warning about the word "entangles".** In late 2026 it isn't a clean test of quantumness. [2612.39828](https://arxiv.org/abs/2612.39828) (23 December 2026, abstract) says the Diósi-Penrose classical model can entangle two plates, at √2 − 1 times the quantum rate. [2510.19714](https://arxiv.org/abs/2510.19714) (abstract) also says classical gravity can entangle, and [2510.23584](https://arxiv.org/abs/2510.23584) (abstract) disagrees. Any theorem must say which local models it covers.

## Who would change their mind?

**If only version 1 were proved: very few people.**

- Those who treat gravity as an ordinary quantum field already believe it. For them, a quiet bench test with no entanglement would already count against gravitons.
- Those who build fully classical theories don't have quantum waves, so it doesn't apply to them.
- We found nobody defending a half-quantum law of nature.

**If the open question were answered:**

- **Bench-test groups** could say what a null result means for gravitons without assuming the standard theory. That matters, because direct proof of quantum waves looks out of reach (2308.12988).
- **Anastopoulos and Hu**, and **Mitrakos and colleagues**, would face a theorem linking the static field to the waves, where they now see a gap.
- **Builders of noisy classical theories** would learn whether they can add quantum waves. A working model would tell bench-test groups that a null result doesn't rule out gravitons.

## What we searched, and when

All on 26 December 2026.

- **arXiv**, about 45 abstract and title searches. Words included: classical Newtonian with gravitons; longitudinal and transverse; Coulomb and photons; Gauss law; Kramers-Kronig; dispersion relation; spectral representation and density; fluctuation-dissipation; response function and commutator; partially quantum; half quantum; degree of quantumness; hybrid; measurement and feedback; Kafri and Milburn; Bohr and Rosenfeld; must be quantised; conformal mode; radiation reaction; Robertson inequality. We also listed new papers on classical gravity and entanglement from 25 November to 26 December 2026.
- **Papers citing the closest ones**, read by title on INSPIRE: 2108.06320 (114), 2112.10798 (204; we checked 2025 and 2026 fully, not every older one), 2207.03138 (51; same), 2601.03214 (9), 2206.02506 (15), 2603.26075 (10), 2611.17642 (3), 2412.04839 (11), 2602.22517 (2).
- **Web**, seven searches on the idea and its converse in different words.
- **Zenodo and GitHub**, by keyword. We found nothing that states the claim. We read only descriptions. The nearest was a [22 December 2026 note](https://zenodo.org/records/25555074) on which noisy classical models can entangle. It isn't about waves.

**Not covered.** Weinberg's 1965 paper in full. Books. Papers behind paywalls. Theses. Talks. The Kafri-Taylor and Kafri-Taylor-Milburn papers, which we know here only through papers that cite them. Titles can hide a relevant remark: paper 1's key sentence isn't in its title or abstract.
