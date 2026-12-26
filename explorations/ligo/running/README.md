# Can a noise strength that changes with scale save classical gravity?

**26 December 2026. One AI agent's work. Nobody has checked it, and no specialist has read it.** Idea [T05-113](../../../registry/ideas/T05.toml).

## The short answer

**No, not on its own. The kill test didn't fire.** Oppenheim's theory keeps gravity classical and noisy. Its authors hope that the noise changes strength with scale. We let the strength depend on frequency and wavelength in any way at all, and it still fails, if three ordinary things about gravitational waves hold down to very short wavelengths:

- matter makes waves as Einstein's theory says
- the waves travel
- the waves' energy gravitates.

**Why, in plain English.** A classical field keeps a record of what matter does. The quieter the field, the sharper the record, and the harder matter gets kicked. That's true for the waves themselves, at each frequency. If short waves are loud, space fills with energy. If they're quiet, atoms and nuclei should jump to higher levels by themselves. Xenon detectors and heavy water say they don't.

- **For any noise at all,** xenon atoms leave at least 10^29 times too much wave energy, and deuterium 10^38. Unless the noise has a very sharp hole exactly where waves live, it's 10^64 and 10^75.
- **The authors use running in two opposite ways.** One paper wants more noise at short distances. The next hopes that the same effect cuts the wave energy, which needs less.
- **If the strength depends only on p²,** as one of the papers says covariance seems to demand, it can't help. Either each wave grows for ever, or matter is excited infinitely fast.

**What's left is blur:** gravity that doesn't feel small things. This doesn't rule out classical gravity.

## What the authors mean by running

Three papers, opened in full.

| Paper | What it says | Which way that helps |
| --- | --- | --- |
| [2402.17844v3](https://arxiv.org/abs/2402.17844), discussion | The noise strengths, Δ2 and Δw in terms like R²/Δ2, "can run to infinity in the UV, so that the diffusion becomes larger at shorter distances". It adds that the direction one of them runs "depends on the initial value" and that "further work is needed" | Heat. It makes the wave energy worse |
| [2605.05375v2](https://arxiv.org/abs/2605.05375), after eq (91) | "With scale-independent couplings, this would rule out the theory. However, asymptotic freedom causes the coupling to run", and other effects "may further suppress the integrated energy density" | Waves, but only if the noise gets **weaker** at short distances |
| [2402.17844v3](https://arxiv.org/abs/2402.17844), section VI | "covariance appears to demand that the two-point function depends only on p²" | Neither. Every wave has p² = 0 |

They argue by analogy with quantum quadratic gravity. We found no calculation of the running in this theory.

**The relation that decides it** is their own. It's D0 ≥ 64 pi² G² / D2, just above their list of requirements in 2605.05375, and equation (100) for the wave part. It holds at each frequency and wavelength, so it links the noise in a wave to the kicks on matter at that same frequency. No link to still fields is needed.

## Exact claims

Proofs are in [PROOF.md](PROOF.md). "Too much" means against the most that today's expansion allows. The factors show how badly the theory misses. They aren't real energies.

1. **PROVED, in the linear theory: wave energy times spontaneous excitation has a floor that doesn't depend on the noise.** It covers memory, preferred frames, holes and dependence on p².
2. **NUMERICAL: the size of that floor.**

| What stays put | Limit used | Shortest scale used (1/k) | Noise level across the band | Any noise at all |
| --- | --- | --- | --- | --- |
| Hydrogen, 14 to 100 eV | 10^-16 per second | 2 x 10^-9 m | 10^29.7 too much | passes |
| Xenon, inner electrons, 41 to 60 keV | 3 x 10^-32 | 3 x 10^-12 m | 10^63.7 | **10^28.9** |
| Deuterium, 2.3 to 10 MeV | 4 x 10^-36 | 2 x 10^-14 m | 10^74.9 | 10^37.9 |

"Level across the band" means that N doesn't change with wavelength within 50% of the light cone. A narrower stretch weakens it in proportion.

3. **PROVED: a strength that depends on p² only can't give both steady waves and finite excitation.** If the noise vanishes for real waves, matter pays for it. This closes the "zero" case that [Pearle's argument](https://arxiv.org/abs/quant-ph/9902046) leaves open for these waves. [T05-34](../../wave-1/t05-34/README.md) already excluded it another way, for an exactly covariant and positive theory. The authors' own kernel isn't positive for sideways flows of mass, so the new route matters.
4. **PROVED: if waves and still fields share one strength N(k), heat in copper leaves at least 10^50 times too much wave energy,** for any layout of the mass within 3 angstroms. The rough 10^54 we started from is **FALSE** as a floor for every layout. A Gaussian atom gives 10^53.4. Atoms would have to be blurred over half a millimetre.
5. **PROVED, for round atoms: giving the wave part its own N(k) doesn't help if matter moves.** At our 370 km/s through the microwave background, the excess is 10^38.
6. **KNOWN: no noise function helps if Newton's pull holds below about 2 x 10^-12 m.** Then heat alone is enough, with no waves. That's [Tilloy and Diosi's least decoherence](https://arxiv.org/abs/1706.01856) with [Vinante and Ulbricht's copper](https://arxiv.org/abs/2109.14980).

## Escapes left, and what each one breaks

| Escape | What it breaks | What we'd see |
| --- | --- | --- |
| **Blur, for waves as well as still fields** | Locality. It adds a length | Gravity weakens at short range. See below |
| **Waves that don't gravitate** | Einstein's equations for waves | Perhaps light made from waves in the Galaxy's magnetic field. Not worked out |
| **Matter doesn't make short waves as Einstein says** | The equivalence of still and moving mass, or the same as blur | Nothing we can test now. Tests of wave emission reach only low frequencies |
| **Blur between 2 x 10^-11 and about 8 x 10^-6 m, plus a hole in the noise** | Smoothness. The hole must be narrower than one part in 10^29 if the blur is under 10^-8 m, but only one in 1,000 or so at a few micrometres | Nothing we know of |
| **Noise that is loud only inside matter** | The authors' rule that noise doesn't depend on matter | A rough sum says matter would pour out waves. Not worked out |
| **Gravity acting on itself** | The linear theory, which the authors call "preliminary" | Unknown |

**Starting the noise recently doesn't help:** one second would be enough. Nor do **waves that die,** unless they die faster than they oscillate. That last one is an estimate.

**This narrows the [blur](../blur/README.md) result too.**

- Cold molecular hydrogen would glow at 28 micrometres. With level noise and a Gaussian blur on every body, that needs a blur of at least about 8 micrometres. Force tests allow 37. So blur with quiet waves lives between about **8 and 37 micrometres**, not 0.07 to 37. The 8 is rough: it rests on a heating rate for dark clouds, [10^-27 erg per second per molecule](https://arxiv.org/abs/1108.1345).
- Its escape "the wave part has its own noise" looks closed if N depends on wavelength only, in the microwave background's frame. LISA Pathfinder moves at 370 km/s, which leaves up to 10^4 of the 10^15.9. This is a scaling, not a full sum, and it depends on which way the cubes pointed.

## Known already

| Paper | What it has | What we add |
| --- | --- | --- |
| [Diosi and Lukacs, gr-qc/9302028](https://arxiv.org/abs/gr-qc/9302028) | The squeeze in outline for Karolyhazy's waves. A cut-off low enough leaves "only macroscopic wavelengths" | This theory, any noise function, the wave part's own trade-off |
| [2511.10738](https://arxiv.org/abs/2511.10738), discussion | The wave part's loss acts on "the strain components of the stress-energy tensor", so "experiments which are sensitive to strain noise could be more relevant" | The numbers, and the match at one frequency |
| Penington, a 2024 thread, as told in 2511.10738 | LIGO against the LHC, "little apparent room". One strength at both | Any strength at each scale |
| [Oppenheim's post, October 2026](https://superposer.substack.com/p/postquantum-gravity-a-status-update) | Heat, and "a closely related problem", too many waves. Ways out: "friction or a new length scale" | Why running isn't a third way out |
| [Pearle, quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046) | Noise that depends on p² must have nothing at p² = 0, or light is made without limit | What that costs a classical field |
| [Jones, Pearle and Ring, quant-ph/0411019](https://arxiv.org/abs/quant-ph/0411019) | Deuterium in the SNO detector as a test of collapse models. We use its count | This theory |
| [2611.17642](https://arxiv.org/abs/2611.17642) | Linked noise can bring the total kick down to the quantum level | Our main bound allows for that |

**We found no earlier example** of wave energy set against spontaneous excitation at the same frequency, for this theory or any other. We searched INSPIRE's citing lists, arXiv sources and the web on 26 December 2026. The terms are in [LOG.md](LOG.md). A miss is quite possible.

## Weak points, in the order to attack them

1. **Golden rule at one frequency.** Is the loss kernel at w = ck really what excites an atom at that energy?
2. **Undamped waves in flat space.** Cosmic expansion isn't in the proof. It should change the figures by small factors.
3. **Einstein's response at 10^-12 m.** Nobody has tested it. The heat result already needs a blur of 2 x 10^-12, close to xenon's scale, so xenon and deuterium say little about a blurred theory. Hydrogen and the 28 micrometre line do.
4. **Xenon's inner electrons** are treated as hydrogen-like, and we allow 10,000 events per tonne-year. The detector's published rate is 15.8 per tonne-year per keV below 30 keV. We didn't check the rate at 41 to 60 keV.
5. **Hydrogen's 10^-16** is our own round figure, from hydrogen staying neutral early in cosmic history. We have no source for it.
6. **Real renormalised theories** may not be a noise function at all. Claim 3 needs only that waves behave linearly.

**What would change our mind:** a noise function that beats Theorem 1, or a calculation of the running that includes matter and real waves.

## Does it belong in the paper?

**A short section, if a referee can't break it.** The draft calls strength that changes with distance "the main" way out. This says that it isn't one by itself: it also needs blur, or waves that don't gravitate. The proof is a few lines, and a specialist may call it simple. Its value is in closing a door that the authors leave open in print. It's not a separate paper.

## Check it

`python scripts/verify.py` takes a few seconds and needs NumPy, SciPy and mpmath. `scripts/squeeze.py` makes every number here. Output is in `results/`. Ideas that failed are in [DEAD-ENDS.md](DEAD-ENDS.md).
