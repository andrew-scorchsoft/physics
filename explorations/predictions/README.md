# What would we see if our results are right?

*26 December 2026. AI work, not refereed and not checked by a specialist. We wrote these down without looking at any dataset, only at published limits.*

**Most of our results predict nothing you could observe.** We went through R01 to R24 and the eleven wave-1 folders. We found seven predictions worth writing down. Five are waiting for better experiments, and two are about things already seen. **None is evidence for a new theory of ours.** Where a prediction matches what established physics expects, we say so.

The most useful thing here is a combined test. Put four of our results together and they say how much an entanglement experiment would settle about gravity, and what would still be left.

## The predictions

| | In one line | The number | Status |
| ---: | --- | --- | --- |
| 1 | If gravity entangles two small spheres strongly enough, the classical theories left need both a long memory and a break with exact relativity | Pass a negativity of 0.0813, after 2.6 s for 1e-14 kg | Waiting |
| 2 | A classical gravity that obeys relativity exactly, with finite noise, wouldn't bend starlight | 0 arcseconds, against 1.75 | Already seen: light bends |
| 3 | If gravity loses dimensions at short range, it must get weaker there. If probabilities stay positive, it can only get stronger | Strengths add to -1, or each is above 0 | Waiting |
| 4 | Without a hiding mechanism, gravity can't pull harder across the cosmos than in the laboratory | mu0 of zero or less, now 0.05 ± 0.22 | Waiting |
| 5 | If time runs slow because it stops and starts, wide atom interferometers should blur | 32% contrast left after 1 s | Waiting |
| 6 | Mirror families can't be hiding behind the Higgs boson | 49 times the Higgs production rate, against a measured 0.97 | Already seen: they aren't there |
| 7 | A lighter but more tightly packed neutron star would mean that its matter changes abruptly | 1 in 1,860 of our random models | Waiting |

[draft.jsonl](draft.jsonl) has the full wording, assumptions, rivals and what would prove each one wrong. [nothing.jsonl](nothing.jsonl) lists the 27 results that predict nothing, or have already been tested, with a sentence each.

## The combined test: must gravity be quantum?

Each result below closes one door. None closes them all.

| Result | What it says | What it leaves open |
| --- | --- | --- |
| T18-01 | Noise and responses, compared up to three at a time, always have a classical copy | So use entanglement between masses you trust to be quantum |
| T05-01 | Memoryless classical gravity can't entangle ordinary spheres, but it can entangle close, wide plates shifted sideways | Shapes, blurred mass, memory |
| T05-34 | A relativistic classical gravity with finite noise can't bend light, whatever its memory | Theories that break exact relativity, have infinite noise or act in odd jumps |
| T05-101 | Watching alone doesn't explain why gravity slows clocks. The slowing has to be put in by hand | Theories that act on the results of the watching |

**Two doors close together.** Suppose an experiment sees more entanglement than memoryless classical gravity allows. A defender could say "my theory has memory". But a theory with memory that also obeys relativity can't bend light, and light bends. So the defender needs memory *and* a break with relativity (or infinite noise, or odd jumps). Neither result says that alone.

**The recipe.**

1. **Use spheres.** Flat bodies are fine too if they face each other and are shifted within 72 degrees of the line joining them. Avoid close plates shifted sideways, where a pass could be classical.
2. **Measure how much entanglement there is.** Two-path classical models can't pass 0.0813, by [Haq's calculation](https://doi.org/10.5281/zenodo.25513293). With four or more paths that ceiling disappears, so keep to two.
3. **Check Newton's force at the same distance.** [Braccini and co-authors](https://arxiv.org/abs/2611.38148) show that this rules out blurred mass, the other way that classical gravity could entangle.
4. **Run for longer.** We argue below that a memory much shorter than the run can't help. This attacks the last gap.

**How far off is it?** Very. In the [original proposal](https://arxiv.org/abs/1707.06050), with a 2.5 second run, quantum gravity gives 0.078, just *under* the ceiling. Haq points this out. We add the coherence needed: each mass must keep its rhythm for more than about 28 seconds. The heaviest objects to show interference, [sodium clusters](https://arxiv.org/abs/2507.21211), are about 40 million times lighter.

**The memory step (CONJECTURE, a sketch and not refereed).** The masses sit still on their paths, so they respond only to the slowest part of the noise. If the memory lasts a time m and the run lasts a time T, the noise trade-off holds for that slowest part just as in the memoryless case, with corrections of about m/T from switching on and off. So memory matters only if it lasts about as long as the run.

**A hint from electricity.** The T05-34 argument also says that a relativistic, finitely noisy *classical* electric field can't push charges apart. Charges do push apart, and that field turned out to be quantum. It's only a hint, but the one case we can check went the quantum way.

## What a surprise would mean

These results also work as a sorting table.

| If someone saw | It would fit | It would count against |
| --- | --- | --- |
| Gravity noise that depends on direction or on the laboratory's motion | Classical gravity, which has to break relativity to bend light | Exact relativity |
| A small graviton mass, with relativity intact | Gravity as an edge effect of ordinary matter (T17-28 forbids only an exactly massless one) | It wouldn't help classical gravity: T05-34 covers that case too |
| Gravity weaker than Newton's below a tenth of a millimetre | Lost dimensions, blurred classical gravity, or a new force that pushes | Any healthy theory with only attractive carriers |
| Entanglement from sideways plates but not from spheres | Classical gravity with linked noise | Quantum gravity, which entangles both |

The third row surprised us. Lost dimensions (T04-01) and classical gravity that fakes entanglement (T05-01) are separate topics, yet both can show up as gravity weakening at short range. One torsion-balance measurement bears on both.

T17-28 gives no size for the graviton's mass, so a null result can never prove it wrong. That's why it's in this table and not in the predictions. The present limit is 1.92e-23 eV ([2603.19019](https://arxiv.org/abs/2603.19019)).

## Paused time and the Planck rate

T05-101 asked whether time could run slow because it keeps stopping and starting. Clocks alone need about 6e23 stops and starts a second. An atom's rest energy is a far faster clock. If the stops freeze that too, and differ between the two arms, [half-metre rubidium interferometers](https://arxiv.org/abs/1604.07810) need more than 3.4e43 a second. That's about 1.9 times the Planck rate, often taken as nature's fastest. So stops at the Planck rate must be shared across more than about 25 cm, or the idea fails. Interferometers with arms metres apart would push that further.

This rests on simple arithmetic and two strong assumptions. We don't expect to see the effect.

## Links we tried and dropped

- **Proton decay and T17-01.** The theorem gives no proton lifetime, no favoured decay and no mass scale. If SU(5) or SO(10) turned out to survive as an unbroken stage, three clean families would leave only Spin(3,11). But seeing a proton decay to a positron and a pion wouldn't prove that. The present limit, 2.4e34 years ([2010.16098](https://arxiv.org/abs/2010.16098)), doesn't touch the theorem.
- **Galaxies without dark matter.** Prediction 4 says that a simple, healthy, linear force can't grow stronger with distance. So it can't replace dark matter. The best-known alternatives already escape, by being non-linear or by adding a push ([MOG](https://arxiv.org/abs/0712.1796)).
- **Quantum signs in the early universe.** T18-01 says that three-point patterns alone always have a classical copy. That limits arguments, not observations.
- **The speed limit on sound (R19).** Hot quark matter isn't in the class of fluids we proved it for.
- **Our own dark-sector models.** Already tested. The v10 examples needed a dark force more than 100 times above the survey ceiling.

## Limits

- Predictions 1 to 3 lean on proofs written by AI. Parts of T05-34 were rewritten after its referee's report.
- The 0.0813 ceiling and the sphere rule are other people's December 2026 preprints, with no peer review that we know of. Haq says that part of the ceiling is numerical.
- The sign rule in prediction 3 was already published ([1006.0984](https://arxiv.org/abs/1006.0984), [2610.25994](https://arxiv.org/abs/2610.25994)). We add the link to lost dimensions, and we didn't search widely for earlier versions of it.
- Prediction 4 has the most assumptions. An expanding universe picks out a frame, so the flat-space proof needn't carry over.
- The caesium bound in prediction 5 takes a slow contrast decay at face value. Its authors call the exact rate hard to determine.
- The odds in prediction 7 depend on how we drew our random models. They aren't odds for real stars.
- We know today's published limits, so "no dataset opened" doesn't mean we were ignorant of the results.

## Check it

`python scripts/arithmetic.py` takes a few seconds and needs NumPy and SciPy. It rebuilds the 0.0813 ceiling and the entangling rate, checks the price-of-lost-dimensions rule on two examples, and prints every other number here.

**Opened for this page on 26 December 2026** (relevant parts, not cover to cover): 1006.0984 (abstract), 1204.1975 (abstract), 1209.1101 (abstract), 1604.07810, 1707.06050, 1912.02067, 2002.11761, 2010.16098, 2104.02835, 2207.00043, 2210.07289, 2411.12026, 2507.21211, 2603.19019, 2610.25994, 2611.38148, 0712.1796 and Zenodo 25513293. We didn't get the supplement of 2002.11761, which gives separate limits for stronger and weaker gravity. The Cassini and Gravity Probe B figures, Zenodo 25304596 and the neutron star papers come from our earlier folders.
