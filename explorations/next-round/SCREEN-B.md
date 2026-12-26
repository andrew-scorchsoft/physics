# Screen B: ten ideas checked before any work

*Done on 26 December 2026 by one AI agent. No specialist has checked it, and nobody has refereed the calculations here.*

## Bottom line

**None of the ten meets the bar as written.** We'd start none of them as headline work. Three leave a small, real leftover, ranked at the end.

| Idea | Verdict | Why, in one line |
|---|---|---|
| T01-08, electron and 10^16 GeV | **KNOWN** in substance | Published papers already say the low cut-off comes from dropping the graviton pole. One predicts our answer |
| T05-57, primordial waves | **FALSE** as written | Today's limits leave the noise about 10^55 times too weak |
| T05-61, horizon equilibrium | **FALSE** as written; the repair is **TRIVIAL** | The allowed noise is too big, not too small, and flat space has no equilibrium either |
| T05-62, second law fixes the noise | **FALSE**, by its own kill test | Random mass raises the average area for any noise strength |
| T05-13, pulsars and friction | **TOO SMALL** | It closes one friction model with a preferred rest frame |
| T05-27, supergravity and a classical metric | **TRIVIAL** or **FALSE** | With the field equations it's one line, and needs no supersymmetry. Without them there's a published counter-example |
| T03-50, codes and weak gravity | **FALSE** (rough scaling) | The bound fades as the coupling goes to zero, so it can't set a minimum |
| T12-42, species ceiling | **FALSE** route, **KNOWN** goal | The number of species cancels in evaporation. A better derivation is published |
| T16-19, axion fingerprint | **KNOWN** | The 2022 paper it cites already proposes it |
| T07-55, causality and SU(5) | **FALSE** as written | An ordinary heavy fermion beats the bound. The repair is textbook |
| T10-01, lattice graviton | **TRIVIAL**, with a loophole | One sign in linear gravity. An extra Gauss law gets round it |
| T19-40, local cost gives Einstein | **TRIVIAL** | "Two derivatives" is the conclusion in disguise |

T05-13 and T05-62 were screened with T05-61, so the table has twelve rows.

## The four that got most effort

### T01-08. Does the electron force new physics below 10^16 GeV?

**Closest papers, all opened and read in part.**

- [2012.05798](https://arxiv.org/abs/2012.05798) derives the low cut-off. Its abstract already says it is "a consequence of applying the positivity bounds under the assumption that the pole may be discarded".
- [2104.09682](https://arxiv.org/abs/2104.09682) gets 10^16 GeV for the Standard Model on that basis.
- [2406.07606](https://arxiv.org/abs/2406.07606) shows, in a string-inspired model, that the 1/m² terms "perfectly cancel" between low and high energies. It then covers our idea: with smearing over a range M, it "seems plausible" that light loops change the bound only by a small relative amount. It adds: "This would be interesting to confirm in explicit examples."
- [2212.04975](https://arxiv.org/abs/2212.04975) argues that light loops feed into the high-energy behaviour, and names electrons.
- [2407.02346](https://arxiv.org/abs/2407.02346) builds bounds away from the forward limit that avoid "the singularities associated with calculable loop effects".
- [2501.17949](https://arxiv.org/abs/2501.17949) does the graviton-loop case.

**Key assumption.** That the sum rules hold at fixed momentum transfer with two subtractions. This doesn't hide the answer. But moving away from zero momentum transfer nearly is the answer.

**Quick kill, done** (`screen-b/photon_smear.py`). We smeared a loop correction with the right general shape. We did not use the exact electron-loop formula or an optimised bound. As m/M falls from 0.1 to 0.0001, the forward term grows a millionfold. The smeared one grows about 15 to 50 times, like a logarithm. The kill didn't fire, in D = 5, 6 or 7. Power counting explains it: the region where the electron mass matters shrinks with the mass.

**Verdict: KNOWN in substance.** The explicit D = 5 and 6 check is a leftover exercise. We found no paper that does it.

### T05-57. Primordial waves would not prove quantum gravity

**Closest papers, all opened and read in part.**

- [1309.5343](https://arxiv.org/abs/1309.5343) (Krauss and Wilczek) says a detection would "firmly establish the quantization of gravity".
- [1211.4678](https://arxiv.org/abs/1211.4678) says classical gravity gives waves too weak to see. It has no metric noise.
- [2605.05375](https://arxiv.org/abs/2605.05375) limits the noise in the leading classical theory. The dimensionless strength D for waves is below 3.3 x 10^-67 (equation 91). Coherence experiments want at least 10^-71.
- [2407.13820](https://arxiv.org/abs/2407.13820) already studies this noise during inflation, but for a dark-matter-like effect, not waves.
- [1608.04216](https://arxiv.org/abs/1608.04216) makes visible waves from gauge fields during inflation. So "a detection might not come from vacuum gravitons" is already known by another route.

**Key assumption.** "Moderately tuned" noise. In an ordinary case this lets the noise be anything at any energy, so yes, it hides the answer.

**Quick kill, done two ways** (`screen-b/tensor_noise.py`). We put the noise of 2605.05375 (equation 82) into exact de Sitter space.

- The first lemma is true. The spectrum freezes and is exactly scale invariant, with power 2D/(3π). An exact integral and a direct evolution agree to 0.3%.
- The size kills it. At the LIGO limit the tensor-to-scalar ratio is about 3 x 10^-59. A ratio of 0.001 needs D about 10^-11, which is 3 x 10^55 times the limit.
- Running can't fix it in the weakly coupled theory. Only about 81 e-folds of energy separate LIGO from 10^13 GeV. The inverse coupling would have to change by about 4 x 10^64 per e-fold. One loop gives something of order one.

**Limits.** Linear waves, steady expansion, and one theory. A freely chosen noise function could still do it, but then nothing is being tested.

**Verdict: FALSE as written.** The reverse is more useful: noise in this theory can't fake primordial waves, which closes a gap in 1211.4678. It's a short corollary of 2605.05375.

### T07-55. Causality limits how much gravity can blur unification

**Closest papers.** [2510.12138](https://arxiv.org/abs/2510.12138) (introduction and method read) bootstraps a pseudoscalar with photons and gravitons, and says it extends to scalars. It bounds the *product* of the photon and graviton couplings, given the four-photon coupling, not the photon coupling alone. [2408.06440](https://arxiv.org/abs/2408.06440) bounds matter content. [0805.0145](https://arxiv.org/abs/0805.0145) (abstract and first page) shows why the operator matters for unification.

**Key assumption.** No new states *below* the unification scale. In an ordinary case this still allows new states just above it. That's the hole.

**Quick kill, done by hand.** Take a heavy charged fermion of mass M that also couples to the 24 with strength y. Integrating it out gives the operator with coefficient α b y M_Pl/(8πM) in Planck units, where b counts the charge. This theory is causal, and stays so when gravity is switched off. So the coefficient grows like M_Pl/M with no Planck-scale limit. For M at 2 x 10^16 GeV it's about 0.08 per simple multiplet, so in practice it takes ten or so to pass one.

**Verdict: FALSE as a Planck-scale bound.** The repaired limit, set by the mass of the new states, is ordinary effective field theory.

### T12-42. A ceiling on species from the second law

**Closest papers.**

- [0710.4344](https://arxiv.org/abs/0710.4344) (abstract) gives the usual black hole bound.
- [2408.06440](https://arxiv.org/abs/2408.06440) (abstract and section 4 read in part) derives a species-type bound from unitarity and analyticity. That's a stronger footing than the second law. It warns that counting species "breaks down near the cutoff".
- [1105.3445](https://arxiv.org/abs/1105.3445) (abstract and scope notes) proves the second law for semiclassical fields. It leaves the large-species regime "for another day", so it doesn't settle this alone.
- [hep-th/9403137](https://arxiv.org/abs/hep-th/9403137) (abstract) finds the law valid "under suitable conditions" in the two-dimensional model our first lemma wanted.
- [gr-qc/9307035](https://arxiv.org/abs/gr-qc/9307035) (abstract) finds the related entropy bound holds for "arbitrarily large number of particle species", once vacuum energies count.

**Key assumption.** That gravity is still semiclassical at length L. The law could only fail where that stops being true, so the "exact constant" can't be computed there.

**Quick kill, done** (`screen-b/species.py`). More species speed up the entropy gained and the entropy lost equally. The ratio is about 1.33 to 1.36 for one species or 10^32. The first lemma's failure never appears in slow evaporation.

**Verdict: FALSE route to a KNOWN result.**

## The rest

### T05-61, T05-62 and T05-13

**T05-61.** A horizon at the Hawking temperature needs noise of about D = (Planck length / horizon radius)². That's our order-of-magnitude estimate. For ten suns it's about 3 x 10^-79. The allowed window in 2605.05375 is 10^-71 to 10^-67. So the noise is far too *big*, the opposite of the claim. Each mass needs its own D, so no universal value works. But constant noise with no matching friction has no equilibrium in empty flat space either: 2605.05375 (section on waves in an expanding universe) says its correlations grow without limit there. The horizon adds nothing. [2504.10587](https://arxiv.org/abs/2504.10587) (abstract and scope read) shows what a hybrid system needs to have a thermal state. **Hidden answer: yes.** "Constant noise" already forbids equilibrium for a single ordinary wave.

**T05-62.** Area goes as M². The average of M² is the square of the average plus the variance, and noise only adds variance. So the average area term goes up for any strength, unless the noise also drains energy on average. That is the idea's own kill condition. Single runs can go down, but so they can in any noisy system.

**T05-13.** We didn't recompute the 10^14 K. The idea needs friction against a preferred rest frame, which is the part a defender would drop. We found no pulsar version in two searches. It would change few minds. Earlier work on friction is in the [classical gravity dead ends](../ligo/classical/DEAD-ENDS.md).

### T05-27. Supersymmetry leaves no room for a classical metric

If the metric commutes with everything, so does the Einstein tensor. If Einstein's equation then holds for operators, all the matter energy commutes too. That kills classical gravity in one line, **with no supersymmetry**. The supercurrent version is the same step. Everyone who works on classical gravity drops that equation and uses averages or noise.

Drop it, and the proposed kill appears to exist already: [1105.0689](https://arxiv.org/abs/1105.0689) (abstract) studies supersymmetric quantum matter on "classical background values" of the supergravity fields. There the symmetry acts on the background by hand and isn't generated by an operator. The idea assumes it is, and that assumption does all the work. **Hidden answer: yes.**

### T03-50. Codes and weak gravity

[1902.07714](https://arxiv.org/abs/1902.07714) and [2005.11918](https://arxiv.org/abs/2005.11918) (both read in part) limit accuracy by the charge spread in each piece of the boundary. Neither has a gauge coupling. In a holographic theory the current's fluctuations grow like 1/e (our scaling, not checked in detail). So the lower limit on error goes like e, and vanishes as e goes to zero. That's the idea's kill. Any limit it did give would be a *maximum* coupling, the wrong way round for weak gravity.

### T16-19. An axion fingerprint

[2206.07053](https://arxiv.org/abs/2206.07053), section 3.4 (read), has it. It fixes the ratio at 8/3, notes the unknown dark matter density, brings in the oscillating dipole experiments, gives a theory error of "about 30%", and says better calculations "can break the degeneracy between the couplings and the local DM density". Newer papers extend it to [orbifold](https://arxiv.org/abs/2511.21830) and [F-theory](https://arxiv.org/abs/2606.09982) models (titles only).

### T10-01. A lattice graviton with linear dispersion

**Quick check, done** (`screen-b/scalar_sign.py`). The only two-derivative energy gives helicity 2 a plus sign and the scalar a minus sign. An R² penalty can't help at long wavelengths. This is the old wrong-sign scalar of linear gravity. The continuum version was studied at length in Hořava gravity, for example [0905.2798](https://arxiv.org/abs/0905.2798) and [0906.3046](https://arxiv.org/abs/0906.3046) (abstracts and scalar sections). [0907.1203](https://arxiv.org/abs/0907.1203) (read in part) finds stable helicity-2 modes with frequency going as k³, and adds more constraints to get k.

**A loophole.** Add a U(1) field whose Gauss law is "divergence of E equals the spatial curvature". Its Coulomb energy goes as k², not k⁴, and turns the scalar energy positive. So the moral, that the energy constraint must be exact, doesn't follow. The idea's words "only exact Gauss law" rule this out by hand. **Unchecked:** we haven't built a lattice version, or searched for this trick on its own.

[1409.2509](https://arxiv.org/abs/1409.2509) (abstract) already has a much stronger obstacle to emergent gravity on a lattice, once gravity is non-linear.

### T19-40. A local cost implies Einstein

A local cubic action for a graviton with only two derivatives, in anti-de Sitter space, *is* Einstein's. So the assumption is the conclusion. Remove it, and Gauss-Bonnet gravity is also local in depth and has a different three-point function. [1610.09378](https://arxiv.org/abs/1610.09378) gets the Einstein form from causality, a much better assumption. [1705.03026](https://arxiv.org/abs/1705.03026) (abstract and summary) gets non-linear Einstein equations from entanglement in a "broad class" of theories, without assuming a gravity dual. So at this order such equations may not single out theories with gravity.

## Leftovers, ranked

None is "open and worth it" against our bar. If someone has a spare hour:

1. **Noise can't fake primordial waves (T05-57 reversed).** *Who would care:* people who say a detection tests quantum gravity, and the authors of the classical theory. Odds of a clear answer: 85%. Odds of changing what physicists think: 3%. It needs a referee, a proper look at the reheating era, and a check of the matter-made waves above.
2. **The explicit smeared electron loop in D = 5 and 6 (T01-08).** *Who would care:* people using the 10^16 GeV limit for dark matter models. Odds of a clear answer: 80%. Odds of changing minds: 5%, since experts already expect it.
3. **The Gauss-law loophole (T10-01).** *Who would care:* the few people building lattice gravitons. Odds of a clear answer: 60%. Odds of changing minds: 2%.

The odds are guesses.

**What this points to.** Most of these fell to an assumption that did the work, or to a number or argument already in print. The best questions here have a published size or sign that could have been looked up first.

## What we searched

All on 26 December 2026.

- **arXiv**, by keyword: gravitational positivity, smeared light loops, classical and postquantum gravity with inflation or tensor modes, open effective field theory, species with the second law, covariant codes with gravity, error correction with weak gravity, supergravity with classical-quantum, emergent gravitons, lattice linearised gravity, Hořava scalar mode, axion with unified theories and dipoles, positivity with unified theories, collapse models with pulsars, stress-tensor three-point functions. Several gave nothing, which may only mean our words were wrong.
- **INSPIRE**, papers citing: 2012.05798, 2406.07606, 2108.05896, 2504.10587, 1309.5343, 2605.05375, 2402.17844, 0907.1203, 2206.07053, 2510.12138. Long lists were cut at 70, newest first.
- **Web search**, three queries, on classical noise in inflation, black hole equilibrium and positivity with an electron loop.
- **Recent weeks.** Papers up to December 2026 showed up. [2610.19149](https://arxiv.org/abs/2610.19149) and version 3 of [2512.13780](https://arxiv.org/abs/2512.13780) give finite positivity bounds in four dimensions. Both weaken the case for T01-08 further.

**Not done.** We searched by keyword and citation only, not GitHub. We read most papers in part, as marked. Nothing we tried to open failed.
