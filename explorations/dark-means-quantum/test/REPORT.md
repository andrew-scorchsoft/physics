# Are the counterexamples already published, and could anyone test them?

**28 December 2026. AI work (Claude). No specialist has checked it, and no second agent has refereed it.** The laws are those in [CLAIMS.md](../CLAIMS.md) and the [counterexample report](../counterexample/REPORT.md), whose claims are taken as unchecked.

## Verdict

1. **The ideas behind both laws are KNOWN.** Pair-only contact noise is in Oppenheim and Reznik (2009). A random constant of nature that costs coherence but not energy is in Unruh and Wald (1995). We found no earlier example of Law 1's exact form, or of either idea used against "dark means gravitons".
2. **Law 1, as written, can't be tested at all.** It acts once, before everything. So it's the graviton law with a different starting state.
3. **Law 4 can't be told from ordinary physics in a single universe.** It's a contact force whose strength we'd measure. Published papers say this plainly.
4. **Laws 2 and 3 can be tested in principle**, because they respond to laboratory matter and heat it. Cold atoms allow about 10¹⁷ times more than a gravity-sized amount. Old neutron stars would rule a gravity-sized amount out by about 10¹⁰, but only if neutrons inside a star count as separate particles.
5. **The extras don't make a tabletop entanglement test worth less.** They do take away the word "only": a dark world could have gravitons *and* something else.

**Does it meet the bar?** No.

## Job 1: earlier work

### Law 1 and its relatives: noise that needs a pair

| Paper | What it has | What's different |
| --- | --- | --- |
| Oppenheim and Reznik, *Fundamental destruction of information and conservation laws*, [0902.2361](https://arxiv.org/abs/0902.2361) (2009). **Closest** | Eq. 3.1: the kick is Q = ∫dx \|x⟩⟨x\| ⊗ \|x⟩⟨x\|, on two particles. Eq. 3.2 puts it in a Lindblad law. "We get a theory which only decoheres two particles when they are in the same place. At all other times, the operator Q does nothing." Eq. 4.1 does it for two fields, Q = ∫dx L⁽¹⁾(x) ⊗ L⁽²⁾(x). Eqs A.7 and A.16 use number densities, and A.16 covers one species. Eq. 11.2 makes it a collapse model | Q is summed over position *inside* the kick, so total momentum is conserved. Law 1 sums over position *outside*, so it isn't. They use it to save momentum conservation, not to keep matter dark. For fields, A.7 matches 3.1 only for slow single particles, and they don't claim that the vacuum is exactly dark there. No covariant scattering-only version |
| Srednicki, *Is purity eternal?*, [hep-th/9206056](https://arxiv.org/abs/hep-th/9206056) (1992) | Sec. 3, eq. 23: noise built from the total mass squared M². "The extra term in eq. (2) vanishes for all one particles states, pure or mixed", but not for two particles | He rejects this version, because its noise matrix mixes H with M² and has a negative eigenvalue. It isn't local either: it doesn't need the particles to be close |
| Unruh and Wald, [hep-th/9503024](https://arxiv.org/abs/hep-th/9503024) (1995) | Eqs 1 and 5: kicks that are projectors on rare values of a local observable, chosen so that λ‖Q\|0⟩‖² is as small as we like | Nearly dark, never exactly. Not a pair test |
| Piccione and Bassi, *Hybrid classical-quantum Newtonian gravity with stable vacuum*, [2502.04996](https://arxiv.org/abs/2502.04996) (2025) | The vacuum is exactly left alone by a gravity law with random collapses | Single particles still lose coherence (sec. V and App. E) |
| Cold-atom two-body loss, such as [2109.11284](https://arxiv.org/abs/2109.11284) and [2606.01835](https://arxiv.org/abs/2606.01835) (abstracts only) | Loss that needs two atoms at one place. Standard, and silent on single atoms by construction | An ordinary effective law with a known cause |

**So:** credit Oppenheim and Reznik for the pair-only contact kick. What's left of Law 1 is the exactly dark, covariant form and its use here. That's small.

### Law 4: a random constant

| Paper | What it has |
| --- | --- |
| Unruh and Wald, Appendix, second model, eqs 27 to 30. **Closest** | λφ⁴ theory with λ "a random variable", probability R(λ). "It is manifest that the new dynamics is causal." Energy, momentum and angular momentum "are exactly conserved in all scattering experiments. The model also is Lorentz covariant." Law 4 is this with φ₁²φ₂² in place of φ⁴. They also name the catch: λ is constant over spacetime, so "information loss will not be 'repeatable'" |
| Oppenheim and Reznik, eqs 6.1 and 6.2 | The kick ∫dx dt L(x,t), with any local L. It commutes with energy and momentum. With L = φ₁²φ₂² that's the same double-commutator form as Law 4 at first order |
| Banks, Peskin and Susskind, [SLAC-PUB-3258](https://inspirehep.net/literature/194105) (1983), sec. 4, after eq. 25 | If the noise is the same at every point and its operators have vacuum quantum numbers, the damage is "only the rather subtle one of violating cluster decomposition" |
| Strominger, *Unitary rules for black hole evaporation*, [hep-th/9410187](https://arxiv.org/abs/hep-th/9410187) (1994), sec. 7, eqs 7.1 to 7.8 | The α's "label non-communicating superselection sectors". "Once an experiment records a given α-value, all future experiments will agree." Averaging over them turns pure states into mixed ones, but that's only "a lack of knowledge of coupling constants" |
| Hawking, *Virtual black holes*, [hep-th/9510029](https://arxiv.org/abs/hep-th/9510029) (1995), end of sec. 5 | Of wormholes: one could "measure all the effective coupling constants up to a certain order. After that, there would be no unpredictability or loss of quantum coherence" |
| Marolf and Maxfield, [2002.08950](https://arxiv.org/abs/2002.08950) (2020), sec. 2.3, eq. 2.23 | The modern version. An observer without access to baby universes "naturally experiences an ensemble". It credits Coleman and Giddings and Strominger |

**Law 4 is KNOWN in all but the choice of operator.** That single particles stay dark follows from energy and momentum conservation. We didn't find it stated.

### Is there a theorem that only constants or quantum fields survive?

**We found no earlier example of claim 5** (local, dark kicks leave only a quantum field in its vacuum and random constants). The nearest results are:

- **Banks, Peskin and Susskind, sec. 4.** For memoryless noise with a real, symmetric, positive matrix, conserving energy forces every kick to commute with H. That's hard "if Qα must be a local operator rather than a global charge".
- **Liu, [hep-th/9301082](https://arxiv.org/abs/hep-th/9301082) (1993), sec. 3.** Proves that step for n-level systems.
- **Srednicki, sec. 3 and 5.** Adds the weakest Lorentz rule and finds nothing left, apart from an example with negative probabilities (eqs 25 to 27). Oppenheim and Reznik, sec. 6, dispute the reach of this.
- **Žnidarič, [1311.4985](https://arxiv.org/abs/1311.4985) (2014), abstract.** On spin rings, no 2-site or 3-site shift-invariant Lindblad law conserves a 2-site energy, apart from trivial Ising types.

All four are memoryless or non-relativistic, and none starts from darkness. Unruh and Wald's constant escapes them because it has unlimited memory. Any proof of claim 5 should be compared with Banks, Peskin and Susskind first.

## Job 2: what would test them

### (a) Pair-only noise

**Law 1 as written: nothing would.** Its extra term acts once at t = -∞, before any preparation. After that everything follows the graviton law. So its state today equals the graviton law's state from a different start: ρ → ρ + L_extra(ρ), then L_graviton. Nobody has the original to compare with. This is one line of algebra from the report's own definition. It also weakens Law 1 as a counterexample: it changes the starting state, not what matter does.

**Laws 2 and 3 do heat laboratory matter.** What follows is for them. λ is free, so there's nothing to predict, only something to bound. **NUMERICAL.**

*The quantity.* K = heating power per volume ÷ pairs per volume (n²/2), in J m³ s⁻¹. It suits a range much shorter than the spacing between particles.

*The gravity-sized scale, by our own definition.* Two masses m within a range ℓ lose coherence at the rate Gm²/(ħℓ). That's the Diósi-Penrose rate. Resolving a distance ℓ costs an energy ħ²/(mℓ²). Multiply, then multiply by the volume 4πℓ³/3. The range drops out: **K_grav = (4π/3) G m ħ.** No theory demands this size. It's a yardstick.

*Worked bound, cold caesium.* Laloë, Mullin and Pearle ([1409.5388](https://arxiv.org/abs/1409.5388), sec. VI, tables I to III) took four Innsbruck condensates, subtracted known heating and cooling, and had 0.6 ± 0.5 nK/s per atom left. They call it "tentative". We work out the density from their atom numbers, trap frequencies and scattering lengths, and use 1.6 nK/s as the upper end.

| | Caesium condensate |
| --- | --- |
| Mean density | 1.6 × 10¹⁹ m⁻³, so a spacing of about 0.4 μm |
| Unexplained power | < 2.2 × 10⁻³² W per atom, 3.6 × 10⁻¹³ W m⁻³ |
| **K** | **< 2.7 × 10⁻⁵¹ J m³ s⁻¹** |
| Per pair closer than 0.2 μm | < 8 × 10⁻³² W |
| K_grav for caesium | 6.5 × 10⁻⁶⁹ J m³ s⁻¹ |
| Bound ÷ gravity-sized | about 4 × 10¹⁷ |

*Range:* roughly 0.2 to 0.4 μm. Shorter kicks throw atoms out of these shallow traps (79 to 158 nK), so they show up as loss, not heat. From the measured lifetimes, a contact event that ejects both atoms happens at less than 2.9 × 10⁻²¹ m³ s⁻¹. That's about 10¹⁹ to 10²⁰ times the gravity-sized rate for ranges of 50 to 10 nm. *Species:* this is one species, so it bounds Law 3 and one-species versions of Law 2. Two-species noise needs a mixture, which we didn't look for.

*Old neutron star, conditional.* PSR J2144-3933 is below 42,000 K ([1901.07998](https://arxiv.org/abs/1901.07998), abstract and fig. 4, for 1.4 solar masses and 10 to 13 km). It radiates less than about 3 × 10²⁰ W. If pair noise heats its neutrons, K < 0.7 to 2.5 × 10⁻⁸¹, against K_grav = 4.9 × 10⁻⁷¹ J m³ s⁻¹. **A gravity-sized amount would be too much by 2 × 10¹⁰ to 7 × 10¹⁰**, for ranges below about 1.5 fm. The catch is large. The counterexample report builds its packets from *stable incoming* particles. If a whole star or a whole nucleus counts as one such particle, neutrons inside it needn't be hit, and this bound disappears. The law has to say which, and at present it doesn't. The sum also ignores correlations between neutrons.

*Checks against the sources.* `pair_heating.py` gets Tilloy and Stace's limit from their eq. 11: 1.3 × 10⁻¹³ m, where they quote about 10⁻¹³ m ([1901.05477](https://arxiv.org/abs/1901.05477)). Two oddities. Their text prints a radiated power of about 10²⁶ W, but 0.28 MK and 10 km give 4 × 10²³ W, and only that gives their limit, so it looks like a misprint. Adler and others ([1901.10963](https://arxiv.org/abs/1901.10963), table I) print 2.85 × 10⁻⁷ W/kg. We get 2.19 × 10⁻⁷ from their quoted 0.28 MK, and their number if the temperature is rounded to 0.30 MK.

*Clocks don't help directly.* Collisional dephasing in optical clocks compares two internal states of nearly equal mass. Noise that couples to mass density treats both alike.

### (b) A random constant contact force

**In one universe there's no observable difference from ordinary physics.** ξ has one value. Every experiment sees the same one. After enough runs we know it, and then nothing is random and no coherence is lost. It's an ordinary contact interaction, like any other coupling we measure.

A toy model shows it (`one_universe.py`, NUMERICAL). Averaged over universes, one run keeps a coherence of 0.61. Given the record of 10, 100 and 10,000 earlier runs, the next run keeps 0.94, 0.994 and 0.9999.

- *Would we notice the force?* If ξ² is of order Gm²/(ħc), the scattering length it adds is the Planck length over 4π, about 1.3 × 10⁻³⁶ m, whatever the mass. Caesium's in these traps is 1.2 × 10⁻⁸ m. So no.
- *Once ξ is known, Law 4 isn't noise.* It's the graviton law plus a definite contact force, with an average pull at zero distance. Whether that breaks "the same average" is a matter of wording, not of experiment.
- *If ξ changed from place to place or time to time*, it would be testable. But then it wouldn't be a constant, and it wouldn't conserve energy and momentum exactly.

So Law 4 is a real gap in a theorem, because an averaged law can't tell "nobody knows ξ" from "ξ is random". It isn't a rival account of nature.

### (c) Graviton law, or graviton law plus dark extras?

| Test | Graviton law alone | With extras |
| --- | --- | --- |
| Heating of a dilute gas that grows as density squared, with ordinary collisions removed | Matter only loses energy at first order | Laws 2 and 3 *add* energy. **The best test we can name.** No predicted size |
| One isolated, stable body in its ground state | Dark | Dark. Sees nothing |
| Entanglement of two separated masses | A definite phase, set by G, the masses and the distances | The same, for contact extras |
| Laws 1 and 4 | - | No test |

**The entanglement test.** Bose and others ([1707.06050](https://arxiv.org/abs/1707.06050)) use masses of about 10⁻¹⁴ kg never closer than about 200 μm. Contact extras need overlap, so they do nothing there. Law 4 does exactly nothing.

One caution, from us and unchecked. Pair noise that reached 200 μm *could* entangle a little by itself. But its average is zero, so it can't give a signed signal. In a two-qubit model (NUMERICAL), a gravity-like phase of 0.1 gives negativity 0.099 and a signed signal of ±0.40. Zero-mean pair noise alone gives negativity 0.0025 and a signed signal of zero. Added to the phase, the noise lowers both. **So measure the size and sign of the phase, and how they change with mass and distance, not just "entangled, yes or no".** That's sensible with or without D196. We haven't shown that a long-range law of this kind is causal and responds to laboratory matter.

**The "matter is dark" test.** Laws 1 to 4 each *contain* the whole graviton law and add to it. (Section 6 of the counterexample report also changes what happens after an emission, but only at t = +∞, where nobody can see it.) So extras don't offer a way to be dark without gravitons. They change the conclusion from "gravitons and nothing else" to "gravitons, perhaps with something else". That's only as good as the step from darkness to gravitons itself, which for general kicks is still a CONJECTURE. And no finite test shows exact darkness.

## Is anything here worth doing?

- A dedicated pair-heating search isn't worth proposing on this basis. There's no predicted size, and the clean bound is 10¹⁷ away from our yardstick.
- The neutron star number is worth a second look only if someone writes a pair-only law that says whether bound neutrons count.
- **For the claim itself:** ask that a law respond to matter made in a laboratory, and that its constants be known. Those two physical conditions remove Laws 1 and 4 without any theorem. Laws 2 and 3 remain.

## What it leaves open

1. Does a pair-only dark law act on neutrons inside a star or nucleus, given that the star or nucleus is itself dark? The answer decides whether a gravity-sized version is already ruled out.
2. Is there a causal, exactly dark, long-range pair law that responds to laboratory matter? If so, a yes-or-no entanglement witness isn't enough.

## What was searched (28 December 2026)

- **arXiv API**, about 55 queries. They cover pair and contact collapse, two-body loss and dephasing, random couplings, baby universes and α-states, energy-conserving Lindblad laws, stable vacuum, and November and December 2026 lists. Many returned nothing, so these are weak evidence of absence.
- **INSPIRE**, about 15. Citing lists read for Srednicki (first 20 of 67) and Oppenheim and Reznik (all 27). For Coleman and for Giddings and Strominger, we saw 20 papers since 2024 from each list.
- **OpenAlex** 8, **Zenodo** public record search 7, **GitHub** 5 repository and 2 code searches, **web** 6. Nothing closer.
- **Not opened:** Coleman, Nucl. Phys. B307, 867 (1988) and Giddings and Strominger, Nucl. Phys. B307, 854 (1988). Both are behind a paywall and the KEK scans refused us. What they say here is second-hand, from Strominger, Hawking, and Marolf and Maxfield. Also not opened: "Conservation laws and evolution of pure states into mixed states" (1993, INSPIRE 363824) and Hawking's 1982 paper.
- **Failed:** Semantic Scholar refused us (error 429). INSPIRE's `refersto:arxiv:` search returned unrelated papers, so we used record numbers.

Scripts: [`pair_heating.py`](scripts/pair_heating.py), [`one_universe.py`](scripts/one_universe.py), with their `.out` files.
