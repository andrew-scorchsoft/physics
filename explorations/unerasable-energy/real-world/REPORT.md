# What the world says about the weight of each kind of energy

**29 December 2026 · Claude Code (Claude Opus 5.6) · Real-world job for [the main question](../QUESTION.md) · Nothing here has met the project's bar**

Every number below comes from the paper beside it, opened today. Kreuzer, Bartlett and Van Buren, Will 1976 and the Zurich pressure paper are behind paywalls, so for those four we read the abstract only. [`check_bounds.py`](check_bounds.py) does the rescaling. No raw data was used, no independent reader has checked this, and the rescaled bounds are first-order estimates.

## Short answer

1. **For anything that can sit still in a box, the question is nearly closed by theory.** A theory whose field responds linearly to a conserved, symmetric energy-momentum tensor sees only the total energy of a closed, steady box (KNOWN, von Laue's theorem). A theory with an action also makes giving and feeling gravity match, so MICROSCOPE's test of falling carries over.
2. **The weak spots are where energy isn't sitting still.** Gravitational waves have never been shown to produce gravity. A black hole merger could hide about as much energy as it radiates in waves without current tests noticing.
3. **No cheap new analysis is worth pre-registering**, so there's no `PREREG.md`. Each candidate is done already, fixed by published numbers, or swamped by a nuisance.
4. **Very few theories would be judged differently.** One, the gravitational aether, was already excluded this way in 2014.

## The parameter

Turn energy E from form A into form B inside a closed box, keeping the total fixed. The outside weight changes by eta_AB E/c². For one kind of energy, write k = weight found / weight expected. General relativity says k = 1, and eta_AB = k_B − k_A.

**Three different things get mixed up:**

| | Asks | Best test |
| --- | --- | --- |
| Passive | Does it *feel* gravity by its energy? | MICROSCOPE: (−1.5 ± 2.3 ± 1.5) × 10⁻¹⁵, titanium against platinum ([2209.15487](https://arxiv.org/abs/2209.15487)) |
| Active | Does it *make* gravity by its energy? | The table below |
| Open box | Energy leaves. Does what's left weigh less by the right amount? | The Sun, pulsars, mergers. These say nothing about whether the departing light or waves make gravity |

**What ties active to passive**
- Any theory from an invariant action conserves momentum, which sets ζ₁ to ζ₄ and α₃ to zero ([Will 2014](https://arxiv.org/abs/1403.7377), section 3.2). Any theory that conserves momentum automatically agrees with Kreuzer ([Will 1976](https://doi.org/10.1086/154164), abstract). KNOWN.
- So the direct active tests only bite on theories without momentum conservation. For the rest, the passive tests are far stronger.

**What makes the static box blind**
- The pressure of trapped light adds to its weight, and the stress in the walls takes away the same amount. Ehlers and others credit this to Misner and Putnam ([gr-qc/0510041](https://arxiv.org/abs/gr-qc/0510041)); Giulini gives von Laue's general version ([gr-qc/0611100](https://arxiv.org/abs/gr-qc/0611100)). KNOWN. Our script repeats it for a photon gas.
- Even a scalar field that responds to the trace gets this right. **So a static conversion test can't pick spin 2 over spin 0**, which matters for L1 and L2.
- To get eta ≠ 0 in a static box, a theory needs something else: a coupling to a charge other than energy, gravity's own energy (the Nordtvedt effect), or failed conservation.

## The bounds

| Energy | Bound on the active side | How direct | Source |
| --- | --- | --- | --- |
| Fluorine against bromine | (1.2 ± 4.4) × 10⁻⁵ | Direct, in a laboratory | [Kreuzer 1968](https://doi.org/10.1103/PhysRev.169.1007) |
| Iron against aluminium | 4 × 10⁻¹², then 3.9 × 10⁻¹⁴ | Direct, but needs a layered model of the Moon. The authors call those assumptions critical | [Bartlett and Van Buren 1986](https://doi.org/10.1103/PhysRevLett.57.21), [Singh et al. 2023](https://arxiv.org/abs/2212.09407) |
| Electrostatic energy in nuclei | ζ₃ < 10⁻⁸ from the 1986 limit. The 2023 limit gives active minus passive below about 5 × 10⁻¹¹ | From the row above, one kind at a time (NUMERICAL) | Will 2014, our rescaling |
| Nuclear binding | About 8 × 10⁻¹¹ | Same (NUMERICAL) | Our rescaling |
| Other conservation parameters | ζ₁ < 2 × 10⁻², ζ₂ < 4 × 10⁻⁵, ζ₄ has no independent bound | Mixed | Will 2014, table 4 |
| Gravity's own energy, weak field | Moon and Earth, (−2.1 ± 2.4) × 10⁻¹⁴ in acceleration | **Passive** | [Biskupek et al. 2020](https://arxiv.org/abs/2012.12032) |
| Gravity's own energy, strong field | Pulsar triple: below 2.6 × 10⁻⁶, then (0.5 ± 1.8) × 10⁻⁶ in acceleration, 95% | **Passive** | [Archibald 2018](https://arxiv.org/abs/1807.02059), [Voisin 2020](https://arxiv.org/abs/2005.01388) |
| Pressure in nuclei | 5% | Weak. The authors themselves say it fits pressure cancelling against surface tension | [Zurich reanalysis 2006](https://doi.org/10.1103/PhysRevD.73.101101) |
| Pressure in neutron stars | None. It mixes with the unknown stiffness of the matter | | [Schwab et al. 2008](https://arxiv.org/abs/0806.0798) |
| Pressure of radiation, first minutes | χ = 1.00 ± 0.14 or 0.84 ± 0.25, by choice of helium data | Direct | [Rappaport et al. 2007](https://arxiv.org/abs/0710.5300) |
| All radiation, against matter | 1 + ζ₄ = 1.066 ± 0.039 or 1.105 ± 0.049, by dataset | Direct | [Narimani et al. 2014](https://arxiv.org/abs/1406.0479) |
| Everything, first minutes | G then / G now = 0.99 (+0.06, −0.05), 2 sigma | Direct | [Alvey et al. 2020](https://arxiv.org/abs/1910.10730) |
| Bosons against fermions | 0.33 to 1.10, 2 sigma | Direct, old data | [Barrow and Scherrer 2004](https://arxiv.org/abs/astro-ph/0406088) |
| Dark matter turning to radiation | Under 3.8% has done so since the microwave sky formed, 95% | Assumes k = 1, so **not** a test of it | [Poulin et al. 2016](https://arxiv.org/abs/1606.02073) |

### Open boxes: does what's left weigh less by the right amount?

All NUMERICAL rescalings of published numbers.

| Conversion | k | What limits it |
| --- | --- | --- |
| The Sun: nuclear energy into light | 0.7 to 1.1, ± 0.2, from [EPM2019](https://arxiv.org/abs/2201.09804) | The solar wind. [MESSENGER](https://pmc.ncbi.nlm.nih.gov/articles/PMC5773540) gives 0.1 to 0.5 ± 0.3. Its error is a formal one and EPM disagrees, so we don't read this as an anomaly |
| Double pulsar: spin into wind and light | 2.6 ± 2.7 | Timing. The term is 2.9(2) × 10⁻¹⁷ against an error of 7.9 × 10⁻¹⁷ ([Kramer et al. 2021](https://arxiv.org/abs/2112.06795)) |
| Core collapse: binding into neutrinos | 0.85 to 1.10 for radii of 11 to 13 km | Assumes the lighter double pulsar formed by electron capture in a core of 1.366 to 1.375 Suns ([Podsiadlowski et al. 2005](https://arxiv.org/abs/astro-ph/0506566)). Uses a fitted formula from general relativity ([Lattimer and Prakash 2000](https://arxiv.org/abs/astro-ph/0002232)), so it checks consistency, not eta |
| Black hole merger: orbit into waves | 1.4 (+1.5, −1.2) from [GW250114](https://arxiv.org/abs/2509.08099); 1.0 (+1.5, −1.2) from [GWTC-4.0](https://arxiv.org/abs/2603.19019), 90% | How well the final mass is known from the end of the signal alone |

**The merger number.** The collaboration compares the final mass predicted from the inspiral with the one read from the rest. They agree to about 7%. That sounds tight, but only about 5% of the mass is radiated (3.0 of 62 Suns in [GW150914](https://arxiv.org/abs/1602.03837)). Measured against the energy actually released, the check is good to roughly ± 130%.
- Both halves use general relativity's waveforms, so this is a consistency check, not a model-free weighing. The collaboration left it out of [GWTC-5.0](https://arxiv.org/abs/2607.19293) because it can show false biases, so treat even ± 130% with care.
- The wave energy near the peak is better known: 1.12 (+0.29, −0.22) of the prediction, from the [measured amplitude](https://arxiv.org/abs/2601.13173). The final mass is the weak link.
- Hidden losses early on are well limited. Dipole radiation is best bounded by the double pulsar ([GWTC-5.0 tests](https://arxiv.org/abs/2607.19293)). The gap is only the merger itself.

## Weakest conversions, ranked

| Rank | Conversion | What we know | Cheaply improved? |
| --- | --- | --- | --- |
| 1 | Anything into **quantum superposition or entanglement energy** | No active bound found. [Fragkos and Pikovski 2025](https://arxiv.org/abs/2503.16198) propose tests with cold molecules and nuclear clocks | No |
| 2 | **Quark-to-hadron change** in the early universe | No direct bound found. The earliest weighing is at the first minutes | No |
| 3 | Anything into **heat**, as a source | A test good to 2 × 10⁻⁶ per kelvin (the level claimed in 1923, as [quoted here](https://arxiv.org/abs/physics/0611173)) limits k only to about 5 × 10⁸. On the passive side, [no change above 1.8 × 10⁻⁸](https://arxiv.org/abs/2105.02114) | No. The effect is 4 × 10⁻¹⁵ per kelvin in copper |
| 4 | Anything into **gravitational waves**, as a source | Memory strength A = 0.26 ± 4.1, 1 sigma, where 1 is expected ([Mitman et al. 2026](https://arxiv.org/abs/2605.27500)). A = 0 is allowed | Slowly. They forecast about 2,000 detections for 1 sigma |
| 5 | **Spin** into anything | k = 2.6 ± 2.7 | With years of timing |
| 6 | **Merging black holes** into waves | Hidden energy up to about the wave energy, 90% | Yes, with loud events and a better-behaved test, but not in minutes |
| 7 | **Electron pairs into light** | Weights before and after agree to between −16% and +35%, 2 sigma. Our rough reading of [Yeh et al. 2022](https://arxiv.org/abs/2207.13133) | Yes, but helium systematics dominate |
| 8 | **Nuclear energy into light** | About ± 20 to 30% | Needs the solar wind |

**Ranks 1 to 3 are weak only for a theory with a special rule for that energy.** Moving electrons and nuclear binding are already inside the atoms tested at 10⁻¹⁴, so heat with its own weight would be strange.

**Rank 4 is the one that bears on our question.** Memory is the permanent mark left by wave energy passing outwards. It's the outside record being written by gravity's own energy, and nobody has seen it. A theory where matter leaves an unerasable record but waves don't isn't directly excluded. It would have to explain why the source shrinks correctly.

## Is there a new analysis worth doing?

**No.** We looked for something using public data and minutes of computing.

| Candidate | Why not |
| --- | --- |
| Hidden energy per merger, in units of its own wave energy | We found no paper quoting this number, but the published tests already fix it to within the errors above. We've seen the answer, so a pre-registration would be for show. A blind version needs separate fits to the two halves of newer signals, which takes far more than minutes. The [GWTC-5.0 paper](https://arxiv.org/abs/2607.19293) dropped the test because it can show false biases even for ordinary signals |
| Memory in the latest catalogue | Done on GWTC-5.0 in May 2026. A few more events barely help |
| Weighing pulsar spin | The next best system, J1906+0746, has a predicted term of 1.6 × 10⁻¹⁵ and a motion correction uncertain by 290 × 10⁻¹⁵ ([2026 timing](https://arxiv.org/abs/2602.05947)). The fast pulsars J1909−3744 and J0437−4715 look good in raw error, but we expect their distances to spoil it |
| Weights of light, pairs and neutrinos in the first minutes | The question was asked in 2004, by Barrow and Scherrer and by [Massó and Rota](https://arxiv.org/abs/astro-ph/0406660). Updating it would mostly measure helium systematics |
| The Sun as a light-weighing scale | Set by the solar wind, not by the orbits |

**What could be useful:** a short review of the "what has actually been weighed as a source" table. [Carlip](https://arxiv.org/abs/gr-qc/9909014) did this for falling kinetic energy after noticing that nobody had. It's a teaching paper, not a breakthrough, and would need a full search first.

**What to watch:** the double pulsar. If timing errors fall about tenfold, it would weigh spin energy directly to roughly 30%. General relativity expects k = 1.

## Would any theory be judged differently?

| Theory | Verdict | Label |
| --- | --- | --- |
| Gravitational aether (pressure's weight is changed, ζ₄ = 1/3) | Excluded at 4 to 5 sigma with fine-scale microwave or galaxy data, though one combination sat halfway ([2014](https://arxiv.org/abs/1406.0479)) | KNOWN |
| Theories without momentum conservation | Hit by the Moon test and ζ₂ | KNOWN |
| Scalar-tensor gravity | **Passes static boxes at lowest order.** It fails through gravity's own energy, and is limited by the pulsar triple and dipole radiation. It's a live rival for K3 | KNOWN pieces, our joining up |
| Verlinde's entropic gravity ([2010](https://arxiv.org/abs/1001.0785)) | Not hit. It takes total energy as its input, so it assumes what we'd test | Our reading |
| Emergent gravity in general | Must explain why everything couples alike. [Carlip 2012](https://arxiv.org/abs/1207.2504) says this is almost completely open for models where space itself emerges. The Moon and MICROSCOPE are the numbers to meet | KNOWN |
| Rastall gravity | [Visser](https://arxiv.org/abs/1711.11500) shows it's general relativity with the energy relabelled. The apparent failure is bookkeeping | KNOWN |
| Unimodular gravity with lost energy | [Josset, Perez and Sudarsky](https://arxiv.org/abs/1604.04183): lost energy turns up as dark energy. The record moves from the outside field into the cosmological constant. None of the bounds here test that | KNOWN |
| Classical gravity with quantum matter | [Oppenheim et al.](https://arxiv.org/abs/2203.01982): the field must jitter, so the record is noisy, not biased. Limited by precision weighing and interference, not by these tests | KNOWN |

## What this means for the main chain

- **L1:** the static version is von Laue's theorem plus linear coupling. Look for new content where the energy moves, or where gravity weighs itself.
- **L2:** static weighing can't tell spin 0 from spin 2. Waves, light bending and gravity's own energy can.
- **K5 (no consequence) mostly applies.** The one open observable tied to the idea is memory: does the energy in gravitational waves write itself into the outside field? General relativity says A = 1, and others are already measuring it. We found no theory in this table that predicts a different A.

## What we searched

29 December 2026, by web and arXiv search: active and passive mass; pressure as a source; radiation, boson and fermion weights in the early universe; solar mass loss; pulsar spin-down mass loss; hidden energy, energy balance and radiated energy in mergers; memory in GWTC-3 to GWTC-5.0; temperature and G. Around 20 queries, so "we found no earlier example" is weak evidence. We looked up only the predicted sizes and quoted errors in the pulsar catalogue, never the measured orbital changes.
