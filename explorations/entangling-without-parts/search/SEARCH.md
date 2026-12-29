# Search: does "entanglement shows gravity isn't classical" survive gravity's constraints?

**29 December 2026 · Claude Code (literature search agent, given the question but not our hopes for it)**

## Short answer

1. **No theorem for gravity found.** The nearest one covers a two-dimensional lattice model of electromagnetism with fixed sources ([2512.19806](https://arxiv.org/abs/2512.19806)). Its authors call the extension to linearised gravity "a central open goal".
2. **No counterexample found that works because of the constraints.** Several published models with classical gravity do entangle masses, but for other reasons, listed below.
3. **The quantum prediction is settled at leading order, if a three-day-old preprint is right.** Xu ([2612.42534](https://arxiv.org/abs/2612.42534)) solves gravity's constraints and finds the entanglement is the same in every gauge considered, at order G.
4. **"How big is the correction?" has two answers, because people mean two things.** Dressing effects are about 10⁻³⁶ in relative size. But in some gauges the constraint term is the whole Newtonian phase. That isn't a correction to what's measured. It changes who is said to carry the interaction.
5. **Partly a convention.** "Was it mediated by the field?" depends on the gauge or on how the system is split. "How much entanglement, and which named models does it rule out?" doesn't.

Against the tests in [QUESTION.md](../QUESTION.md): **K1** isn't met for the theorem, though Xu has done much of the calculation. **K2** looks met for the predicted entanglement at order G. **K3** is met for the word "mediated", and several papers already say so. K4 wasn't my job.

## How far I read

- **All or most of the text:** 2208.09489, 2511.02683, 2512.17024.
- **The main sections:** 2512.19806 (introduction, sections 2, 3, 5 and 6), 2612.42534 (sections I to III, VI and part of the appendix).
- **Only the passages found by keyword:** everything else below, unless marked "abstract only". A gap I report in one of those means I didn't find it there, not that I checked every page.
- Titles and authors were checked against the arXiv API on 29 December 2026. Nothing here was re-derived, and no specialist has checked it.

## The papers that matter most

### Xu, *Gravitational entanglement: a gauge-invariant field-theoretic approach using gravitational dressing*, [2612.42534](https://arxiv.org/abs/2612.42534) (26 Dec 2026)

- **Has:** linearised gravity with two matter fields. It solves the energy and momentum constraints with matter as an operator, and includes the dressing. Eq. (3.48): the entanglement (negativity) differs between the allowed linear gauges only at order G².
- **Has:** "the gravitational constraints alone can generate entanglement, even though they carry no independent dynamical degrees of freedom" (section VI). The constraint part and the radiative part are each gauge invariant at order G.
- **Has:** a set-up where the constraint part vanishes at leading order and only the radiative part entangles. A model with the same constraint term but a classical average radiative field would give none there.
- **Lacks:** any no-go theorem for a classical field, and any mention of LOCC (local operations and classical communication, the usual argument). It gives no size for the order G² difference. It leaves a realistic version of the special set-up open.
- **Care:** one author, a preprint, no referee yet. It says it used AI tools.

### Spalvieri, Garmier, Giacomini, *Local Operations and Field Mediated Entanglement without a Local Tensor Product Structure*, [2512.19806](https://arxiv.org/abs/2512.19806) (v2, July 2026)

- **Has:** a two-dimensional lattice gauge model with Gauss's law. The physical states split into sectors, and within each one the two labs and the rest do factorise (eqs. 32 and 43). Box 4.3: "No operationally accessible entanglement can be generated through the exclusive use of classical communication and generalized local operations." The proof applies the ordinary theorem in each sector.
- **Lacks:** gravity, constraints that don't commute, moving or spread-out sources, the continuum, and any correction size. Section 6 says that for linearised gravity "an explicit construction is still lacking and might present difficulties".

### Boulle and Franzmann, *Subsystems (in)dependence in GIE proposals*, [2512.17024](https://arxiv.org/abs/2512.17024) (Phys. Rev. D 114, 025015)

- **Has:** commutators of dressed fields in linearised gravity. One can be removed by choosing the dressing. The other (eq. 4.11) can't. They conclude that the masses aren't strictly independent subsystems.
- **Has sizes,** for 10⁻¹⁴ kg and 10⁻⁶ m: Gm/(c²L) ≈ 10⁻³⁶ (eq. 6.3), and about 10 per second if the rest-energy phase is kept (eq. 6.4). Without that phase it is 4 × 10⁻⁴⁴ per second (eq. 6.6), "entirely negligible in magnitude".
- **Fair reading:** they say this "does not undermine the practical viability" of the experiments. It "does qualify the logical force of the step 'observation ⇒ gravity is quantum'".
- **Lacks:** a theorem either way about a classical field.
- **Our remark, not theirs:** eq. (6.4) is (Gm/c²L)(mc²/ħ) = Gm²/(ħL). That is the rate of the entangling phase itself. So the "large" commutator looks like the Newtonian interaction, not an extra effect. We didn't find this said in the paper.

### Di Biagio, *Gravity-induced entanglement is not a theory-independent witness of nonclassicality of the gravitational field*, [2511.02683](https://arxiv.org/abs/2511.02683) (v5, Sept 2026)

- **Has:** a split of "locality" into two assumptions: separate state spaces, and interaction only through the field. In Coulomb gauge the first holds and the second fails. In Lorenz gauge it is the other way round, because of the constraints. "The assumptions of the LOCC-like no-go theorems are not gauge-independent" (section IV.C), and linearised gravity is "entirely analogous".
- **Has:** the lattice theorem's mediation step "is still gauge-dependent, as it would not hold in the Coulomb gauge".
- **Has:** a table of theories. None that predicts the entanglement breaks only the classicality assumption.
- **Lacks:** a gravity calculation and any correction size. It argues its conclusion and doesn't prove a theorem.

## The rest, one line each

**Constraints, and whether the field counts as a separate thing**

| Paper | Has | Lacks |
| --- | --- | --- |
| Fragkos, Kopp, Pikovski [2206.00558](https://arxiv.org/abs/2206.00558) | Table I: the theorem's assumptions fail differently in Lorenz gauge, Coulomb gauge and direct-action theory. Pre-assuming locality is "a matter of taste" | Gravity is by analogy with electromagnetism |
| Christodoulou, Di Biagio, Howl, Rovelli [2207.03138](https://arxiv.org/abs/2207.03138) | Only the relative distance is physical, and it depends on field and particles together. The split into parts is "always conventional" | Theorem, size |
| Christodoulou and others [2202.03368](https://arxiv.org/abs/2202.03368) | The phases are gauge-invariant differences in action (eqs. 7 to 9). The supplement says the apparatus must be included to conserve energy and momentum | A classical-field theorem |
| Chen, Giacomini, Rovelli [2207.10592](https://arxiv.org/abs/2207.10592) | Linearised gravity with a split source. Source and field do factorise (section 5). What can't be factorised is the field in different regions. The constraints commute at this order (appendix A) | Back-reaction, theorem |
| Anastopoulos, Lagouvardos, Savvidou [2103.08044](https://arxiv.org/abs/2103.08044) | Only matter has degrees of freedom in the Newtonian regime (section 6.1), so constraints "likely require a reappraisal" of local operations | A replacement theorem |
| Huggett, Linnemann, Schneider [2205.09013](https://arxiv.org/abs/2205.09013) | The choice between the two pictures is "not of the kind that can be settled empirically" (section 5) | Theorem, size |
| Franzmann [2405.21031](https://arxiv.org/abs/2405.21031) | Gravity undermines independent local subsystems, "a major obstacle" for modelling these tests | Theorem |
| Toccacelo [2606.03688](https://arxiv.org/abs/2606.03688) | In some gauges, rejecting LOCC "does not straightforwardly translate" into gravity being quantum. Suggests a ladder of narrower tests | Calculation with constraints |
| Feng, Marletto, Vedral [2311.08971](https://arxiv.org/abs/2311.08971) | Theorem from a conserved quantity that is a sum of a matter part and a field part | It assumes that sum, which constraints put in doubt (our remark) |
| Oppenheim, Weller-Davies [2011.15112](https://arxiv.org/abs/2011.15112) | Constraints for a classical field with quantum matter. The algebra "doesn't close without additional constraints". They couldn't build a version that satisfies them, at least without further restrictions | Entanglement |

**Dressing and localisation in gravity.** None of these treats the entanglement experiments, as far as I found.

| Paper | Has |
| --- | --- |
| Donnelly, Giddings [1607.01025](https://arxiv.org/abs/1607.01025), [1507.07921](https://arxiv.org/abs/1507.07921) | An operator that carries energy or momentum must be dressed out to long distance. Observables don't form local commuting sets, already at leading order in G |
| Donnelly, Giddings [1805.11095](https://arxiv.org/abs/1805.11095), Giddings [1903.06160](https://arxiv.org/abs/1903.06160) | A partial repair: at first order, outside measurements can see only the total energy, momentum, angular momentum and boost charges |
| Giddings [2112.03207](https://arxiv.org/abs/2112.03207) | Leading effects that let outsiders recover information are "exponentially suppressed" |
| Raju [2110.05470](https://arxiv.org/abs/2110.05470); Chowdhury, Papadoulaki, Raju [2008.01740](https://arxiv.org/abs/2008.01740) | The property that lets regions be independent holds in other gauge theories and fails in gravity. The first covers bounded regions surrounded by their complement (section 1.2.2) |
| Folkestad [2311.09403](https://arxiv.org/abs/2311.09403) | In classical gravity, enough matter nearby can restore independence |

**The original theorems**

- Bose and others [1707.06050](https://arxiv.org/abs/1707.06050): "a simple assumption: the gravitational interaction between two masses is mediated by a gravitational field". Outside fields "can only make local operations". Constraints didn't come up in what I read.
- Marletto and Vedral [1707.06036](https://arxiv.org/abs/1707.06036): the first mass "interacts with C only, and so does" the second. Separate systems from the start.
- Galley, Giacomini, Selby [2012.01441](https://arxiv.org/abs/2012.01441): the same three-part structure, in theories more general than quantum mechanics.
- Ludescher, Loveridge, Galley, Müller [2507.13201](https://arxiv.org/abs/2507.13201): extends the theorem to infinite systems. My keyword search found no mention of gauge or constraints.
- Di Biagio and others [2305.05645](https://arxiv.org/abs/2305.05645): derives the "each mass touches only the field" step from relativity for a scalar field. It says a Coulomb term would spoil "mediation from the get go".

**Classical models that do entangle, and why**

| Paper | Which assumption goes |
| --- | --- |
| Hall, Reginatto [1707.07974](https://arxiv.org/abs/1707.07974); hybrid van Hove theory [2601.21555](https://arxiv.org/abs/2601.21555), [2609.31209](https://arxiv.org/abs/2609.31209) | The rules for joining quantum and classical systems |
| Döner, Großardt [2205.00939](https://arxiv.org/abs/2205.00939) | A Bohm-like model with a classical spacetime |
| Trillo, Navascués [2411.02287](https://arxiv.org/abs/2411.02287); Layton, Panella [2612.39828](https://arxiv.org/abs/2612.39828) (23 Dec 2026) | Diósi-Penrose gravity: the monitoring step is non-local |
| Aziz, Howl [2510.19714](https://arxiv.org/abs/2510.19714) | Matter fields between the masses. Disputed by [2511.07348](https://arxiv.org/abs/2511.07348), [2511.19242](https://arxiv.org/abs/2511.19242) and [2607.03429](https://arxiv.org/abs/2607.03429) |

Braccini, Panella, Serafini, Bose and Oppenheim [2611.38148](https://arxiv.org/abs/2611.38148) turn the non-local loophole into a number. Existing short-range gravity tests cap the smearing length at about 1.7 mm.

**Causality and gravitons**

- Martín-Martínez and Perche [2208.09489](https://arxiv.org/abs/2208.09489): a classical field steered by the quantum sources also gives the entanglement expected in the proposed tests. In their estimate the quantum part of the field matters about 10¹⁴ times less, unless the test gets close to the light-crossing time.
- Belenchia and others [1807.07015](https://arxiv.org/abs/1807.07015) and Danielson, Satishchandran, Wald [2112.10798](https://arxiv.org/abs/2112.10798): in a thought experiment, causality ties the Newtonian entanglement to gravitons.
- Carney [2108.06320](https://arxiv.org/abs/2108.06320): Newtonian entanglement plus relativity and unitarity implies a massless particle.
- Mitrakos and others [2601.03214](https://arxiv.org/abs/2601.03214): entanglement through the Newtonian interaction alone doesn't imply gravitons. Uses scalar models.

## How big are the corrections?

Compare each with the entangling phase, Gm²t/(ħd).

| Effect | Size | Source |
| --- | --- | --- |
| Dressed fields failing to commute, removable part | about 10⁻³⁶ | 2512.17024, eq. (6.3) |
| Same, part that can't be removed, slow motion only | 4 × 10⁻⁴⁴ per second | 2512.17024, eq. (6.6) |
| Same, with the rest-energy phase | about the phase itself | eq. (6.4), our reading |
| Changing gauge | nothing at order G. Order G² not sized | 2612.42534, eq. (3.48) |
| Quantum part of the field | about 10⁻¹⁴ | 2208.09489 |
| Constraint term in Coulomb-like gauges | all of the phase. A relabelling | 2511.02683, 2206.00558 |

**The correction that could matter in a lab comes from recoil.** Gravity's constraints force energy and momentum to balance, so splitting a mass must push something else the other way.

- Céleri, Soares-Pinto, Vanzella [2607.08819](https://arxiv.org/abs/2607.08819) work out the loss of coherence from this. With the apparatus included, the total mass dipole is fixed. The gravitational entanglement then comes from configurations "differing only in higher multipole moments". They leave open how this changes the entanglement in a real protocol.
- Christodoulou and others [2202.03368](https://arxiv.org/abs/2202.03368) argue the apparatus drops out if it is heavy and its field is uniform across the experiment.
- **Our rough estimate, unchecked:** the recoiling support carries an equal and opposite dipole, however heavy it is. If it sits a distance R from the other mass, and the masses are r apart, its share of the entangling phase is about (r/R)³. For r = 0.2 mm and R = 1 cm that is about 10⁻⁵. It is far larger than any dressing effect, but it is ordinary Newtonian physics.
- On Zenodo, Mausberg ([23245274](https://zenodo.org/records/23245274), abstract only) treats a shared support that entangles the masses mechanically.

## The three closing questions

**Is a theorem or counterexample for gravity published?** We found neither, in the sense asked. Xu is a calculation within quantum gravity, not a statement about classical gravity. The classical models that entangle don't do it through the constraints.

**What precise statement is still open, and would it matter to experimenters?**

- **Direct gap:** a gravity version of the lattice theorem. The sectors would be labelled by energy, momentum and similar charges, which local operations change. Theorists would use it. It wouldn't change an experiment, since the predicted entanglement is already fixed.
- **More useful, and our suggestion (CONJECTURE, not a published question we can quote):** suppose a classical field obeys gravity's constraints with quantum matter as the source. If they hold exactly, the field is fixed by matter operators, so it can't be a separate classical system. If they hold only on average or with noise, how much entanglement is allowed for a given noise and smearing length? One inequality linking entangling rate, noise and constraint violation would tell experimenters which measurements to combine.
- **Not enough yet to call that new.** Noise against decoherence is already studied for classical gravity ([2307.02557](https://arxiv.org/abs/2307.02557), search summary only), and Layton and Panella bound the entangling rate by the distance from a local theory. It needs its own search first.

**Is it all convention?** No, but much of it is. The label "mediated by the field" is, and Di Biagio, Fragkos and others, and Huggett and others said so before us. The amount of entanglement isn't, nor is the list of models a result would exclude. The defensible claim is "this rules out every theory in which the masses are separate systems that touch only a classical field". The papers above already allow that wording.

## What I searched, 29 December 2026

- **INSPIRE, papers citing the two closest:** 2512.19806 has 8, and 2512.17024 has 8. By title, none is a gravity version of the lattice theorem. Of the most recent, I looked inside [2610.31729](https://arxiv.org/abs/2610.31729), [2611.39946](https://arxiv.org/abs/2611.39946) (scalar field) and [2611.38148](https://arxiv.org/abs/2611.38148). [2610.03726](https://arxiv.org/abs/2610.03726) (Bell tests of gravity) I didn't open. I also listed the 17 papers citing 2511.02683.
- **arXiv API:** about 19 queries. They combined entanglement with dressing, gauge, LOCC, Gauss's law, diffeomorphism, constraints, mediators, recoil, apparatus, hybrid classical-quantum gravity and "holography of information". I also listed the 60 newest papers on gravity-induced entanglement. "Gauge + mediated + LOCC" returned only 2512.19806.
- **Web:** five searches.
- **Zenodo, public search only:** nothing on constraints and the theorem. Nearest was Boudjerada, [10.5281/zenodo.22089916](https://doi.org/10.5281/zenodo.22089916), which says it isn't about gauge fields.
- **GitHub, repository search:** three hits for gravity-mediated entanglement, none relevant.
- **Limits:** a different vocabulary could still hide something, especially in constrained quantisation or quantum reference frames. Papers from the last week may not be indexed yet.
