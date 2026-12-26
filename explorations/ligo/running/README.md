# Can a noise strength that changes with scale save classical gravity?

**26 December 2026, second version. AI work. One hostile AI referee ([REFEREE.md](REFEREE.md)) broke two things in the first version. The repairs here are new and nobody has checked them. No specialist has read any of it.** Idea [T05-113](../../../registry/ideas/T05.toml).

## The short answer

**No, not on its own.** Oppenheim's theory keeps gravity classical and noisy, and its authors hope that the noise changes strength with scale. Let the strength depend on frequency and wavelength in any way at all. If Newton's pull works as usual inside atomic nuclei, a cold lump of copper must still gain at least **0.049 watts per kilogram**. The best measurements allow about 10^-11.

**Why, in plain English.** A classical field keeps a record of where matter is. If the field is quiet, the record is sharp, and making it knocks matter about. If the field is noisy, the noise knocks matter about. You can swap one for the other, but the two together can't fall below a floor, and gravity's own pull sets that floor. Knocked matter warms up.

**This is known in substance.** Tilloy and Diosi found the floor in 2017. Vinante and Ulbricht set it against copper in 2021. What we add is small: the noise may depend on frequency and wavelength, the matter may be in any thermal state, and there's a number for carbon-12.

**What's left** is changing gravity itself: its pull must fade below about 2 picometres, where nobody has tested it. This doesn't rule out classical gravity.

## The main result

**Theorem. PROVED, KNOWN in substance.** Suppose matter feels gravity only through a classical field phi = chi T + n, linear in the matter T. Let the noise n have spectrum S_phi(w, k), of any form. Let S_f be the extra loss of coherence once the field's history is given, not linked to n. Then S_phi S_f >= hbar² |chi|²/4, and so S_phi + S_f >= hbar |chi|. For slow matter under Newton's law, that is at least 4 pi hbar G/k² at every frequency below ck. A cold solid whose nuclei lie within a radius a then gains at least 3 hbar G/(2a³) watts per kilogram, however the noise strength runs.

It assumes a linear theory, Newton's law down to a, loss that is noise and not friction, noise that isn't linked to the kicks, and forces that don't depend on velocity. The proof is in [PROOF.md](PROOF.md), section 1.

| Test | Least effect, for any noise | Seen | Too much by |
| --- | --- | --- | --- |
| Heat in copper | 0.049 W/kg | 10^-11 W/kg ([source](https://arxiv.org/abs/2109.14980)). We allow 10^-10, ten times what it quotes | **5 x 10^8** |
| Carbon-12 lifted to 4.44 MeV | 7 x 10^-16 per second | under 7 x 10^-36 (all 1,329 [Borexino](https://arxiv.org/abs/0808.2868) events) | 10^20 |

**Are copper's nuclei that small? Yes, with room to spare.**

- The measured charge radius is 3.882 fm for copper-63 and 3.902 fm for copper-65 (root mean square, [IAEA table](https://www-nds.iaea.org/radii/charge_radii.csv)).
- "All within 6 fm" is **FALSE**. Smooth fits to scattering data ([2505.04876](https://arxiv.org/abs/2505.04876)) leave 2 to 4% outside. Leaving that part out gives 0.045 to 0.047.
- A bound with no edge is better: at least 15 hbar G/(7 (7/3)^1.5 s³) for a root mean square mass radius s. At 3.9 fm it's 0.071. **0.049 holds up to 4.42 fm.** The neutrons would have to sit 0.9 fm further out than the protons to break it. We have no source for copper's neutrons.

**Carbon-12** uses the least rate for any shape inside 4 fm. Soft shapes put 23 to 40% of the strength further out, but their full rate is higher, 0.8 to 1.6 x 10^-15.

## What two independent answers agreed on

A second agent got only the question. Its answer is in [blind/REPORT.md](blind/REPORT.md). Both say:

- running alone doesn't help if Newton's law holds inside nuclei
- quiet waves mean shaken matter, so a hole in the noise where waves live doesn't help by itself
- what's left is gravity that can't feel small things.

It led with heat and we led with waves. The referee preferred heat, and so do we: one line of proof, one measurement, one length, no cosmology.

**Running does do something.** It removes the clash between LIGO and heat if atoms are only known to be smaller than 3 angstroms. It doesn't remove the clash with wave energy, if waves share that strength. And it doesn't remove heat at all if Newton's law holds inside nuclei.

## The second argument: waves

This one says something about gravity that fades below picometres, where heat is silent. It needs more:

- matter makes waves as Einstein's theory says
- the waves travel
- the waves' energy gravitates
- **matter doesn't lose energy to gravity faster than Einstein says.** The first version left this out, and without it the claim is **FALSE**.

Then, at each frequency, loud waves fill space with energy and quiet ones make atoms and nuclei jump by themselves. The product of the two has a floor (PROVED, [PROOF.md](PROOF.md), Theorem 1). Its size is NUMERICAL, in powers of ten above what cosmic expansion allows:

| What stays put | Ceiling used, per second | Shortest 1/k | Noise level near the light cone | Any noise |
| --- | --- | --- | --- | --- |
| Hydrogen, 14 to 1,000 eV | 10^-16 | 2 x 10^-10 m | 35.5 | 2.5 |
| Xenon, inner electrons, 41 to 60 keV | 7 x 10^-28 | 3 x 10^-12 m | 63.7 | 28.9 |
| Deuterium, 2.3 to 10 MeV | 1 x 10^-21 | 2 x 10^-14 m | 74.9 | 37.9 |

For xenon and deuterium the ceiling is half Einstein's own emission rate. Any limit would do: unless the noise is this quiet, deuterium couldn't exist. For hydrogen it's the rate at which cosmic rays ionise thin clouds ([1111.6936](https://arxiv.org/abs/1111.6936)). With a safer 10^-15 its last column is 1.5.

**The best objection:** quiet atoms need roughly the energy of zero-point waves. For any noise the floor is, within about 100, a quarter of a quantum per mode, and nobody knows why ordinary zero-point energy doesn't gravitate.

**Smaller results,** in PROOF.md: noise that depends on p² only can't give both steady waves and calm matter (PROVED, but the growth may be only logarithmic, so it isn't a limit by itself). One strength N(k) for waves and still fields leaves 10^50 times too much wave energy, for any layout within 3 angstroms. If only the waves' N(k) counts and matter moves at 370 km/s, it's 10^38.

## Is a 1 micrometre blur allowed, or 11 to 37?

**Both answers are right.** Molecular hydrogen would glow at 28 micrometres unless gravity is blurred by about **11 micrometres** (8 if only the noise that blurred matter feels is counted). Force tests allow 37. That assumes noise that is level near the light cone. The other agent's 1 micrometre model has a hole there: its noise is 10^17 times quieter at 28 micrometres. It's a survivor of these tests, not shown to be viable. The energy of its still-field noise is undecided, and nobody has worked out whether it overheats the [coldest known neutron star](https://arxiv.org/abs/1901.07998).

## Ways out

| Escape | What it costs |
| --- | --- |
| **Gravity's pull fades** below about 2 x 10^-12 m, or 10^-5 m if the noise is level near the light cone | A new length. We'd see gravity weaken at short range |
| **Friction.** A record that also cools matter can leave ground states alone. For a noise with a sharp hole, about 100 per second would hide xenon's kicks. For level noise it would take 10^37 | A new force on matter. **The published theory has none:** once the metric's history is fixed, its action (eq (5) of [2605.05375](https://arxiv.org/abs/2605.05375)) adds only loss. Models with it exist ([2504.10587](https://arxiv.org/abs/2504.10587), [1408.6460](https://arxiv.org/abs/1408.6460)). In copper it must act like a bath colder than the copper, which is below a thousandth of a kelvin. A bath near 1 kelvin changes nothing (Vinante and Ulbricht) |
| **Noise linked to the kicks** | Beats the heat floor, not Theorem 1. The published action has no such link. [2611.17642](https://arxiv.org/abs/2611.17642) needs only its Regime II for one object |
| **Waves that don't gravitate** | Einstein's equations for waves. Escapes only the second argument |
| **Gravity acting on itself** | Unknown. The authors call their bounds from the linear theory "preliminary" |

## Known already, and what the authors say

- **The floor:** [Tilloy and Diosi](https://arxiv.org/abs/1706.01856). Time-local floors: [Fabiano et al](https://arxiv.org/abs/2603.26075). The trade-off: [Oppenheim et al](https://arxiv.org/abs/2203.01982). [Layton et al](https://arxiv.org/abs/2307.02557) already say that heat excludes cut-offs below 10^-15 m, and [Vinante and Ulbricht](https://arxiv.org/abs/2109.14980) exclude 10^-14 m.
- **Atoms and nuclei as tests of classical noise:** Pearle and Squires 1994 (not opened) and [quant-ph/0001041](https://arxiv.org/abs/quant-ph/0001041), then [Jones, Pearle and Ring](https://arxiv.org/abs/quant-ph/0411019).
- **Waves:** [Diosi and Lukacs](https://arxiv.org/abs/gr-qc/9302028) have the squeeze in outline, and [another paper](https://arxiv.org/abs/gr-qc/9304037) (abstract only) has charges radiating. [2306.10094](https://arxiv.org/abs/2306.10094) escapes by dropping the wave equation. Quantum limits on measurement hold the same trade-off; the closest is the [energetic quantum limit](https://arxiv.org/abs/gr-qc/9907057). [Pearle](https://arxiv.org/abs/quant-ph/9902046) has the p² problem.
- **On running,** two of the authors' papers seem to pull in opposite directions. [2402.17844](https://arxiv.org/abs/2402.17844) hopes that noise is "larger at shorter distances", which helps heat. [2605.05375](https://arxiv.org/abs/2605.05375) hopes that running cuts the wave energy, which needs less noise there. We found no calculation of it.

**We found no earlier example** of the wave product, the carbon-12 number or the heat floor for noise that depends on frequency. Searched 26 December 2026: INSPIRE citing lists, arXiv and the web ([LOG.md](LOG.md)). The search on carbon was thin.

## Weak points, in the order to attack them

1. **Newton's law inside nuclei.** Nobody has tested it. The authors say short distances aren't understood.
2. **Gravity must feel where each nucleus is,** not its average cloud. If it felt only the cloud, copper would be about at the limit (Vinante and Ulbricht get 12 against 10 pW/kg).
3. **Friction** is ruled out by the form of the theory, not by an experiment.
4. For waves: summed wave energy must gravitate, and expansion isn't in the proof.

**In the paper:** one short paragraph under "Strength that changes with distance", with copper first and the level-noise wave numbers second. Not a separate note.

**Check it:** `python scripts/verify.py` takes a few seconds and `scripts/squeeze.py` makes every number of ours here. Failures, including the FALSE first version, are in [DEAD-ENDS.md](DEAD-ENDS.md).
